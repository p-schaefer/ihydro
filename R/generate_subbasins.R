#' Delineate the subbasin of every stream link
#'
#' Subbasins come from the D8 flow directions and the stream raster
#' ([whitebox::wbt_subbasins()]); the subbasins of links with sampling points
#' are split at the points. Writes `Subbasins_poly`, and adds `sbbsn_area` to
#' `stream_links_attr`.
#'
#' @param input An `ihydro` object with the outputs of `.attrib_streamline()`.
#' @param points The sampling points given to [generate_vectors()], or `NULL`.
#' @param return_products,temp_dir,verbose As in [generate_vectors()].
#' @return The `ihydro` object.
#' @noRd
.generate_subbasins <- function(
  input,
  points,
  return_products = FALSE,
  temp_dir = NULL,
  verbose = FALSE
) {
  .check_ihydro(input)
  .check_flag(return_products)
  .check_flag(verbose)

  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)
  db_fp <- input$outfile

  # WhiteboxTools reads and writes the rasters below as files in temp_dir
  .local_tool_options(temp_dir)
  for (layer in c("dem_d8", "dem_streams_d8_sub")) {
    terra::writeRaster(
      read_ihydro(input, layer),
      file.path(temp_dir, paste0(layer, ".tif")),
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }

  # ── One polygon per link: the area that drains to it, not through another ─
  whitebox::wbt_subbasins(
    d8_pntr = "dem_d8.tif",
    streams = "dem_streams_d8_sub.tif",
    output = "Subbasins.tif"
  )

  .say(verbose, "Converting subbasins to polygons")
  subbasins <- terra::rast(file.path(temp_dir, "Subbasins.tif")) |>
    terra::as.polygons(dissolve = TRUE) |>
    sf::st_as_sf() |>
    dplyr::mutate(sbbsn_area = sf::st_area(geometry))
  names(subbasins)[1] <- "link_id"

  site_id_col <- .read_site_id_col(db_fp)
  stream_links <- dplyr::left_join(
    read_ihydro(input, "stream_links"),
    .read_link_attrs(input, site_id_col),
    by = "link_id"
  )

  if (!is.null(points)) {
    .say(verbose, "Splitting subbasins at sampling points")
    subbasins <- .split_subbasins_at_points(
      subbasins,
      stream_links,
      site_id_col,
      temp_dir,
      verbose
    )
  }

  stream_links <- stream_links |>
    dplyr::left_join(
      subbasins |>
        tibble::as_tibble() |>
        dplyr::select(link_id, sbbsn_area) |>
        dplyr::mutate(link_id = .link_id_chr(link_id)),
      by = "link_id"
    )

  # ── Write to the GeoPackage ─────────────────────────────────────────────
  .write_table(
    db_fp,
    sf::st_drop_geometry(stream_links),
    "stream_links_attr",
    indexes = c("link_id", "trib_id")
  )
  # one geometry type for the whole layer, which is what a GIS expects of it
  .write_layer(
    db_fp,
    sf::st_cast(subbasins, "MULTIPOLYGON"),
    "Subbasins_poly"
  )
  .write_layer(db_fp, dplyr::select(stream_links, link_id), "stream_links")
  # writing a layer anew drops its indexes; lookups are by link_id
  .index_link_id(db_fp, c("Subbasins_poly", "stream_links"))

  # ── Return ──────────────────────────────────────────────────────────────
  output <- input[!names(input) %in% c("subbasins", "links")]
  if (return_products) {
    output <- c(list(subbasins = subbasins, links = stream_links), output)
  }

  .clean_temp_files(temp_dir)
  structure(output, class = "ihydro")
}

#' Split the subbasins of links with sampling points at the points
#'
#' @param subbasins `sf` polygons, one per link of the unsplit network, with
#'   numeric `link_id` and `sbbsn_area`.
#' @param stream_links `sf` points: the outlets of the links after the split
#'   (text `link_id`), with the site ID column.
#' @return `subbasins`, with one polygon per piece in place of each polygon of
#'   a split link.
#' @noRd
.split_subbasins_at_points <- function(
  subbasins,
  stream_links,
  site_id_col,
  temp_dir,
  verbose
) {
  # The pieces of every link that has a sampling point, with the outlet of
  # each piece, nested by the link they were cut from
  pieces <- stream_links |>
    dplyr::mutate(
      link_id = as.numeric(link_id),
      target_crs = list(sf::st_crs(subbasins))
    ) |>
    dplyr::filter(
      floor(link_id) %in%
        floor(link_id[!is.na(!!rlang::sym(site_id_col))])
    ) |>
    dplyr::mutate(link_id_base = floor(link_id)) |>
    dplyr::select(
      link_id_base,
      link_id,
      tidyselect::any_of(site_id_col),
      target_crs
    ) |>
    tibble::as_tibble() |>
    dplyr::rename(point = geom) |>
    dplyr::group_by(link_id_base) |>
    tidyr::nest() |>
    dplyr::ungroup() |>
    dplyr::left_join(
      subbasins |>
        dplyr::select(-sbbsn_area) |>
        tibble::as_tibble() |>
        dplyr::rename(subb_poly = geometry),
      by = c("link_id_base" = "link_id")
    )

  progressr::with_progress(enable = verbose, {
    p <- progressr::progressor(steps = nrow(pieces))
    pieces$new_subb <- furrr::future_pmap(
      list(
        data = pieces$data,
        link_id = pieces$link_id_base,
        subb_poly = pieces$subb_poly,
        temp_dir = rep(list(temp_dir), nrow(pieces)),
        p = rep(list(p), nrow(pieces))
      ),
      .options = furrr::furrr_options(
        globals = FALSE,
        seed = NULL,
        scheduling = 1L
      ),
      .split_subbasin_worker
    )
  })

  split_subbasins <- pieces |>
    dplyr::select(new_subb) |>
    tidyr::unnest(cols = new_subb) |>
    sf::st_as_sf() |>
    dplyr::mutate(sbbsn_area = sf::st_area(geometry))

  subbasins |>
    dplyr::filter(!link_id %in% pieces$link_id_base) |>
    dplyr::bind_rows(split_subbasins) |>
    dplyr::arrange(link_id)
}


# ── Worker function for parallel subbasin splitting ───────────────────────────

#' Split the subbasin of a link at its sampling points (parallel worker)
#'
#' @param data The pieces of the link: their `link_id`, outlet `point` and
#'   `target_crs`.
#' @param link_id ID of the link the pieces were cut from.
#' @param subb_poly The link's subbasin polygon.
#' @param temp_dir Directory with `dem_d8.tif`; the worker's files go there
#'   too, named after `link_id` so that workers do not share any.
#' @param p A `progressr` progressor.
#' @return `sf` polygons of the pieces (`link_id`, `sbbsn_area`).
#' @noRd
.split_subbasin_worker <- carrier::crate(
  function(data, link_id, subb_poly, temp_dir, p) {
    `%>%` <- magrittr::`%>%`

    # A link with a single piece keeps its subbasin
    if (nrow(data) == 1) {
      catch_poly <- data %>%
        dplyr::select(link_id) %>%
        dplyr::mutate(geom = sf::st_geometry(subb_poly)) %>%
        sf::st_as_sf(crs = data$target_crs[[1]]) %>%
        dplyr::mutate(sbbsn_area = sf::st_area(geom)) %>%
        dplyr::select(link_id, sbbsn_area, geom)
      p()
      return(catch_poly)
    }

    # Several pieces: the basins of their outlets, inside the link's subbasin
    pnt_file <- file.path(temp_dir, paste0("Tempsite_", link_id, ".shp"))
    sf::write_sf(
      data %>% dplyr::select(link_id, point) %>% sf::st_as_sf(),
      pnt_file
    )

    cr <- terra::vect(subb_poly)
    d8_cropped <- terra::rast(file.path(temp_dir, "dem_d8.tif"))
    terra::crs(cr) <- terra::crs(d8_cropped)

    d8_cropped <- terra::crop(
      d8_cropped,
      y = cr,
      mask = TRUE,
      snap = "near",
      touches = FALSE,
      filename = file.path(
        temp_dir,
        paste0("d8_", link_id, ".tif")
      ),
      overwrite = TRUE
    )

    # Absolute paths: a parallel worker does not see the parent's
    # whitebox working directory (wbt_options(wd = ...)), so relative paths
    # would resolve against whatever directory the worker inherited.
    whitebox::wbt_unnest_basins(
      d8_pntr = file.path(temp_dir, paste0("d8_", link_id, ".tif")),
      pour_pts = pnt_file,
      output = file.path(temp_dir, paste0("Catch_", link_id, ".tif"))
    )

    catch_fls <- list.files(temp_dir)
    catch_fls <- catch_fls[
      startsWith(catch_fls, paste0("Catch_", link_id, "_")) &
        grepl("[.]tif$", catch_fls)
    ]
    if (length(catch_fls) == 0L) {
      stop("whitebox::wbt_unnest_basins() wrote no output for link ", link_id)
    }
    catch_rast <- terra::rast(file.path(temp_dir, catch_fls))
    catch_rast[is.na(catch_rast)] <- 0
    catch_rast[catch_rast > 0] <- 1
    catch_rast <- terra::app(catch_rast, sum)
    catch_rast[catch_rast == 0] <- NA

    catch_poly <- catch_rast %>%
      terra::as.polygons() %>%
      sf::st_as_sf() %>%
      sf::st_join(data %>% sf::st_as_sf()) %>%
      dplyr::mutate(sbbsn_area = sf::st_area(geometry)) %>%
      dplyr::select(link_id, sbbsn_area, geometry)

    p()
    catch_poly
  }
)
