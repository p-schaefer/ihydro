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
    .write_wbt_raster(
      read_ihydro(input, layer),
      file.path(temp_dir, paste0(layer, ".tif"))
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
    subbasins <- .split_subbasins_at_points(subbasins, input, temp_dir)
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
#' Every stream cell is labelled with its link (after the split at sampling
#' points), and [whitebox::wbt_watershed()] gives every cell the label of the
#' first stream cell it drains to: the subbasin of each piece of a split link.
#' One run of the tool for the whole network; its run time does not grow with
#' the number of sampling points.
#'
#' The labels are the positions of the link IDs among the sorted IDs (1, 2,
#' 3, ...): the IDs of the pieces of a link (`10.1`, `10.2`) are not told
#' apart in a single precision raster once they are large (see
#' `.vectorise_split_links()`), whole numbers are, up to about 16.7 million.
#'
#' @param subbasins `sf` polygons, one per link of the unsplit network, with
#'   numeric `link_id` and `sbbsn_area`.
#' @param input The `ihydro` object, with the stream cells and their links
#'   after the split (`stream_points`, `stream_points_attr`).
#' @param temp_dir The WhiteboxTools working directory, with `dem_d8.tif`.
#' @return `subbasins`, with one polygon per piece in place of each polygon of
#'   a split link.
#' @noRd
.split_subbasins_at_points <- function(subbasins, input, temp_dir) {
  cells <- read_ihydro(input, "stream_points") |>
    dplyr::inner_join(
      read_ihydro(input, "stream_points_attr") |>
        dplyr::select(ID, link_id),
      by = "ID"
    )
  link_id <- as.numeric(cells$link_id)
  pieces <- link_id != floor(link_id)
  split_links <- unique(floor(link_id[pieces]))
  if (length(split_links) == 0L) {
    return(subbasins)
  }

  d8 <- terra::rast(file.path(temp_dir, "dem_d8.tif"))
  link_ids <- sort(unique(link_id))
  outlets <- terra::rast(d8)
  outlets[terra::cellFromXY(d8, sf::st_coordinates(cells))] <- match(link_id, link_ids)
  .write_wbt_raster(outlets, file.path(temp_dir, "link_cells.tif"))

  whitebox::wbt_watershed(
    d8_pntr = "dem_d8.tif",
    pour_pts = "link_cells.tif",
    output = "link_basins.tif"
  )

  # Only the pieces of the split links are polygonised
  basins <- terra::rast(file.path(temp_dir, "link_basins.tif"))
  piece_idx <- which(floor(link_ids) %in% split_links)
  basins <- terra::classify(basins, cbind(piece_idx, piece_idx), others = NA)

  split_subbasins <- basins |>
    terra::as.polygons(dissolve = TRUE) |>
    sf::st_as_sf()
  names(split_subbasins)[1] <- "link_id"
  split_subbasins <- split_subbasins |>
    dplyr::mutate(
      link_id = link_ids[round(link_id)],
      sbbsn_area = sf::st_area(geometry)
    )

  subbasins |>
    dplyr::filter(!link_id %in% split_links) |>
    dplyr::bind_rows(split_subbasins) |>
    dplyr::arrange(link_id)
}
