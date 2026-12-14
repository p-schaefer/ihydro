#' Vectorise the stream network and attribute its links and cells
#'
#' The first half of [generate_vectors()]: stream link attributes, stream
#' lines, sampling points, and the upstream and downstream links of every
#' link. Writes `stream_lines`, `stream_links`, `stream_points`, their
#' attribute tables, and the sampling point layers.
#'
#' @param input An `ihydro` object from [process_flowdir()].
#' @param extra_attr,points,site_id_col,snap_distance,break_on_noSnap,return_products,temp_dir,compress,verbose
#'   As in [generate_vectors()].
#' @return The `ihydro` object.
#' @noRd
.attrib_streamline <- function(
  input,
  extra_attr = c(
    "link_slope",
    "cont_slope",
    "USChnLn_To",
    "Elevation",
    "StOrd_Hack",
    "StOrd_Str",
    "StOrd_Hort",
    "StOrd_Shr"
  ),
  points = NULL,
  site_id_col = NULL,
  snap_distance = NULL,
  break_on_noSnap = TRUE,
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
) {
  .check_ihydro(input)
  extra_attr <- .match_extra_attr(extra_attr)

  if (!is.null(points)) {
    .check_site_id_col(site_id_col)
    if (is.null(snap_distance)) {
      snap_distance <- Inf
    }
    if (!is.numeric(snap_distance)) {
      cli::cli_abort("{.arg snap_distance} must be numeric.")
    }
    .check_flag(break_on_noSnap)
  } else {
    # without sampling points, every link is its own "site"
    site_id_col <- "link_id"
  }
  .check_flag(return_products)
  .check_flag(verbose)
  .check_flag(compress)

  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)
  db_fp <- input$outfile

  # WhiteboxTools reads and writes the rasters below as files in temp_dir
  .local_tool_options(temp_dir, compress = compress)
  gdal_arg <- if (compress) "COMPRESS=NONE" else NULL
  temp_file <- function(name) file.path(temp_dir, name)

  for (layer in c("dem_d8", "dem_streams_d8_sub", "dem_final")) {
    .write_wbt_raster(
      read_ihydro(input, layer),
      temp_file(paste0(layer, ".tif")),
      gdal = gdal_arg
    )
  }
  dem_final <- terra::rast(temp_file("dem_final.tif"))
  names(dem_final) <- "Elevation"
  .write_wbt_raster(
    dem_final,
    temp_file("Elevation.tif"),
    gdal = gdal_arg
  )
  d8 <- terra::rast(temp_file("dem_d8.tif"))
  network_crs <- terra::crs(dem_final)

  # ── Links: one raster per attribute, and the lines ──────────────────────
  .say(verbose, "Calculating stream link attributes")
  .compute_stream_attr_rasters(extra_attr)
  stream_lines <- .vectorise_links(
    temp_file("link_id.tif"),
    temp_file("dem_d8.tif"),
    network_crs
  )

  # ── Stream cells: one point per cell, with the attributes of its link ───
  .say(verbose, "Extracting stream link attributes")
  stream_points <- .stream_cell_attrs(temp_dir, extra_attr)

  # Virtual stream cells: D8 flow paths that process_flowdir() put back below
  # kept streams when it trimmed the network (stream_keep_thresh)
  virtual_cells <- NULL
  if ("dem_streams_d8_virtual" %in% ihydro_layers(input)$layer_name) {
    virtual_cells <- read_ihydro(input, "dem_streams_d8_virtual")
  }
  stream_points <- .flag_virtual_points(stream_points, virtual_cells)

  # ── Sampling points: each one ends a link ───────────────────────────────
  snapped_points <- NULL
  original_points <- NULL
  site_points <- NULL
  if (!is.null(points)) {
    .say(verbose, "Snapping points")
    sites <- .read_sampling_points(points, site_id_col, like = stream_points)
    original_points <- sites$collapsed
    site_points <- sites$all

    snapped <- .snap_points_to_streams(
      sites$collapsed,
      stream_points,
      site_id_col,
      snap_distance,
      break_on_noSnap
    )
    stream_points <- .split_links_at_points(stream_points, snapped, site_id_col)
    stream_points$link_lngth <- .split_link_lengths(stream_points, d8)
    snapped_points <- stream_points |>
      dplyr::select(link_id, tidyselect::any_of(site_id_col)) |>
      dplyr::filter(
        !is.na(link_id),
        !dplyr::if_any(tidyselect::any_of(site_id_col), is.na)
      )
    stream_lines <- .vectorise_split_links(stream_points, temp_dir, network_crs)
  }

  # Virtual length of each link (after any split at sampling points), and
  # lines along the virtual cells
  virtual <- .virtual_stream_attrs(stream_points, d8 = d8)
  stream_points <- virtual$final_points
  stream_lines_virtual <- virtual$lines

  # ── Links: attributes at each link's outlet cell, and its neighbours ────
  .say(verbose, "Identifying upstream and downstream links")
  neighbours <- .adjacent_links(stream_points, d8)

  # `virtual` describes a stream cell; links have `virt_lngth`
  stream_links <- .link_outlets(stream_points) |>
    dplyr::select(-tidyselect::any_of("virtual")) |>
    dplyr::full_join(neighbours$upstream, by = c("link_id", "trib_id")) |>
    dplyr::full_join(neighbours$downstream, by = c("link_id", "trib_id"))

  if (any(duplicated(stream_links$link_id)) || any(duplicated(stream_links$ID))) {
    cli::cli_warn("Duplicated link_id/ID detected; check upstream/downstream IDs.")
  }

  # process_flowdir() bridges the gaps of a trimmed network with virtual
  # streams. Networks trimmed by ihydro 0.1.2 and earlier can still have them.
  gaps <- .find_stream_gaps(
    stream_links,
    stream_points,
    d8 = d8,
    streams = terra::rast(temp_file("dem_streams_d8_sub.tif"))
  )
  if (nrow(gaps) > 0L) {
    cli::cli_warn(c(
      "{nrow(gaps)} link{?s} {?has/have} no downstream link, but {?its/their} D8 flow path reaches another link (gaps of up to {max(gaps$gap_cells)} cells).",
      "i" = "Catchments of the links below the gaps will miss the area above them.",
      "i" = "The stream network was trimmed ({.arg stream_keep_thresh}) by an earlier version of ihydro. Rerun {.fn process_flowdir} (or {.fn process_hydrology}), which now bridges such gaps with virtual streams."
    ))
  }

  # ── Write to the GeoPackage ─────────────────────────────────────────────
  .write_table(
    db_fp,
    sf::st_drop_geometry(stream_links),
    "stream_links_attr",
    indexes = c("link_id", "trib_id")
  )
  .write_table(
    db_fp,
    sf::st_drop_geometry(stream_points),
    "stream_points_attr",
    unique_indexes = "ID",
    indexes = c("link_id", "trib_id")
  )
  .write_table(db_fp, tibble::tibble(site_id_col = site_id_col), "site_id_col")

  .say(verbose, "Writing vector layers to GeoPackage")
  layers <- list(
    snapped_points = snapped_points,
    original_points = site_points,
    stream_links = dplyr::select(stream_links, link_id),
    stream_lines = stream_lines,
    stream_points = dplyr::select(stream_points, ID)
  )
  for (layer in names(layers)) {
    if (!is.null(layers[[layer]])) {
      .write_layer(db_fp, layers[[layer]], layer)
    }
  }
  .index_link_id(db_fp, "stream_links")

  # Lines along the virtual stream cells (none: remove the layer of an
  # earlier run)
  if (!is.null(stream_lines_virtual)) {
    sf::write_sf(
      sf::st_cast(stream_lines_virtual, "MULTILINESTRING"),
      db_fp,
      layer = "stream_lines_virtual",
      delete_layer = TRUE,
      append = TRUE
    )
  } else if ("stream_lines_virtual" %in% ihydro_layers(input)$layer_name) {
    sf::st_delete(db_fp, layer = "stream_lines_virtual", quiet = TRUE)
  }

  # ── Return ──────────────────────────────────────────────────────────────
  products <- c(
    "stream_lines",
    "stream_lines_virtual",
    "links",
    "points",
    "snapped_points",
    "original_points"
  )
  output <- input[!names(input) %in% products]
  if (return_products) {
    output <- c(
      list(
        stream_lines = stream_lines,
        stream_lines_virtual = stream_lines_virtual,
        links = stream_links,
        points = stream_points,
        snapped_points = snapped_points,
        original_points = original_points
      ),
      output
    )
  }

  .clean_temp_files(temp_dir)
  structure(output, class = "ihydro")
}


# ══════════════════════════════════════════════════════════════════════════════
# Internal helpers
# ══════════════════════════════════════════════════════════════════════════════

# `link_class` (and `link_type`) of the stream cell at a sampling point. Classes
# 1 to 5 are those of whitebox::wbt_stream_link_class().
.link_class_sample_point <- 6
.link_types <- c(
  "Exterior Link",
  "Interior Link",
  "Source Node (head water)",
  "Link Node",
  "Sink Node",
  "Sample Point"
)

# The optional attributes of generate_vectors(), in the order they are listed
.extra_attr_choices <- c(
  "link_slope",
  "cont_slope",
  "USChnLn_To",
  "Elevation",
  "StOrd_Hack",
  "StOrd_Str",
  "StOrd_Hort",
  "StOrd_Shr"
)

#' Match `extra_attr`
#'
#' Like `match.arg(several.ok = TRUE)`, but `character(0)` and `NULL` ask for
#' none of the attributes (`match.arg()` refuses an empty vector, and takes
#' `NULL` for the first choice).
#' @return The matched attribute names, or `character(0)`.
#' @noRd
.match_extra_attr <- function(extra_attr, call = rlang::caller_env()) {
  if (length(extra_attr) == 0L) {
    return(character(0))
  }
  if (!is.character(extra_attr)) {
    cli::cli_abort("{.arg extra_attr} must be a character vector.", call = call)
  }
  match.arg(extra_attr, .extra_attr_choices, several.ok = TRUE)
}

#' Check `site_id_col`
#' @noRd
.check_site_id_col <- function(site_id_col, call = rlang::caller_env()) {
  if (!is.character(site_id_col) || length(site_id_col) != 1) {
    cli::cli_abort(
      "{.arg site_id_col} must be a single character string.",
      call = call
    )
  }
  if (site_id_col == "link_id") {
    cli::cli_abort("{.arg site_id_col} cannot be {.val link_id}.", call = call)
  }
}

#' Compute the stream attributes with WhiteboxTools, one raster each
#'
#' Reads `dem_d8.tif`, `dem_streams_d8_sub.tif` and `Elevation.tif` in the
#' WhiteboxTools working directory, and writes `<attribute>.tif` there.
#' @noRd
.compute_stream_attr_rasters <- function(extra_attr) {
  d8 <- "dem_d8.tif"
  streams <- "dem_streams_d8_sub.tif"

  # Always needed
  whitebox::wbt_stream_link_identifier(d8_pntr = d8, streams = streams, output = "link_id.tif")
  whitebox::wbt_stream_link_class(d8_pntr = d8, streams = streams, output = "link_class.tif")
  whitebox::wbt_stream_link_length(d8_pntr = d8, linkid = "link_id.tif", output = "link_lngth.tif")
  whitebox::wbt_tributary_identifier(d8_pntr = d8, streams = streams, output = "trib_id.tif")
  whitebox::wbt_farthest_channel_head(d8_pntr = d8, streams = streams, output = "USChnLn_Fr.tif")

  # On request. (`Elevation` needs no tool: it is the DEM.)
  of_streams <- list(
    StOrd_Hack = whitebox::wbt_hack_stream_order,
    StOrd_Str = whitebox::wbt_strahler_stream_order,
    StOrd_Hort = whitebox::wbt_horton_stream_order,
    StOrd_Shr = whitebox::wbt_shreve_stream_magnitude,
    USChnLn_To = whitebox::wbt_length_of_upstream_channels
  )
  for (attribute in extra_attr) {
    output <- paste0(attribute, ".tif")
    if (attribute == "link_slope") {
      whitebox::wbt_stream_link_slope(
        d8_pntr = d8,
        linkid = "link_id.tif",
        dem = "Elevation.tif",
        output = output
      )
    } else if (attribute == "cont_slope") {
      whitebox::wbt_stream_slope_continuous(
        d8_pntr = d8,
        streams = streams,
        dem = "Elevation.tif",
        output = output
      )
    } else if (attribute %in% names(of_streams)) {
      of_streams[[attribute]](streams = streams, d8_pntr = d8, output = output)
    }
  }
  invisible(NULL)
}

#' Vectorise a raster of link IDs
#'
#' @param link_raster,d8_raster Paths of the rasters of link IDs and of the D8
#'   pointer.
#' @param crs CRS of the rasters.
#' @return `sf` lines with `link_id`, on the cell centres.
#' @noRd
.vectorise_links <- function(link_raster, d8_raster, crs) {
  shp <- sub("\\.tif$", "_lines.shp", link_raster)
  whitebox::wbt_raster_streams_to_vector(
    streams = link_raster,
    d8_pntr = d8_raster,
    output = shp
  )
  lines <- sf::read_sf(shp) |>
    dplyr::select(link_id = STRM_VAL)
  sf::st_crs(lines) <- crs
  .lines_to_cell_centres(lines, terra::rast(link_raster))
}

#' One point per stream cell, with the attributes of the cell
#'
#' @return `sf` points with `link_id`, the cell number `ID`, and one column
#'   per attribute raster (names abbreviated to 10 characters).
#' @noRd
.stream_cell_attrs <- function(temp_dir, extra_attr) {
  link_cells <- terra::as.points(terra::rast(file.path(temp_dir, "link_id.tif")))

  attributes <- c("link_class", "link_lngth", "trib_id", "USChnLn_Fr", extra_attr)
  files <- file.path(temp_dir, paste0(attributes, ".tif"))
  rasters <- lapply(files[file.exists(files)], terra::rast)

  values <- suppressWarnings(suppressMessages(
    terra::extract(do.call(c, rasters), link_cells)
  ))
  values <- values |>
    dplyr::mutate(link_type = .link_types[match(link_class, 1:5)]) |>
    tibble::tibble() |>
    dplyr::select(ID, link_class, link_type, tidyselect::everything())

  names(values) <- abbreviate(names(values), 10)
  dplyr::bind_cols(sf::st_as_sf(link_cells), values)
}

#' Read the sampling points
#'
#' @param like `sf` whose CRS the points are projected to.
#' @return `list(all, collapsed)`: the points as given (site ID column first),
#'   and one point per site (the centroid of the site's points).
#' @noRd
.read_sampling_points <- function(points, site_id_col, like) {
  points <- sf::st_as_sf(.process_input(
    points,
    align_to = terra::vect(utils::head(like[, 1]))
  ))
  if (!site_id_col %in% names(points)) {
    cli::cli_abort("{.arg site_id_col} must be a column in {.arg points}.")
  }

  collapsed <- points |>
    dplyr::filter(!sf::st_is_empty(points)) |>
    dplyr::group_by(!!rlang::sym(site_id_col)) |>
    dplyr::summarize(
      dplyr::across(tidyselect::contains("geom"), sf::st_union)
    ) |>
    sf::st_centroid() |>
    dplyr::ungroup()

  list(
    all = dplyr::select(points, tidyselect::any_of(site_id_col), tidyselect::everything()),
    collapsed = collapsed
  )
}

#' The nearest feature of `y` within `maxdist`, as a join for [sf::st_join()]
#'
#' For each feature of `x`, the index of the nearest feature of `y`, or none
#' when it is further than `maxdist`: map units for a projected CRS, metres
#' for a geographic one (as `nngeo::st_nn(k = 1, maxdist)`, which this
#' replaces with identical results).
#' @noRd
.nearest_within <- function(x, y, maxdist, ...) {
  out <- vector("list", nrow(x))
  out[] <- list(integer(0))
  if (nrow(x) == 0L || nrow(y) == 0L) {
    return(out)
  }
  idx <- sf::st_nearest_feature(x, y)
  d <- as.numeric(sf::st_distance(x, y[idx, ], by_element = TRUE))
  keep <- !is.na(d) & d <= maxdist
  out[keep] <- as.list(idx[keep])
  out
}

#' Snap each site to its nearest stream cell
#'
#' Sites snap to cells inside links, not to the first or last cell of a link
#' (so each split leaves two pieces), nor to virtual stream cells (no stream
#' was mapped there).
#'
#' @param sites `sf` points, one per site.
#' @return `sf` with one row per stream cell that a site snapped to: the
#'   cell's `ID`, its `link_id` and the site ID (of the first site, when
#'   several sites snap to one cell).
#' @noRd
.snap_points_to_streams <- function(
  sites,
  stream_points,
  site_id_col,
  snap_distance,
  break_on_noSnap
) {
  snap_targets <- stream_points |>
    dplyr::filter(
      virtual == 0L,
      !is.na(link_type),
      !link_type %in%
        c(
          "Link Node",
          "Sink Node",
          "Source Node (head water)"
        )
    ) |>
    dplyr::group_by(link_id) |>
    dplyr::filter(USChnLn_Fr != max(USChnLn_Fr)) |>
    dplyr::select(ID, link_id)

  snapped <- suppressWarnings(
    suppressMessages(
      sf::st_join(
        sites,
        snap_targets,
        join = .nearest_within,
        maxdist = snap_distance
      )
    )
  )

  # Place each site on its stream cell
  snapped <- snapped |>
    tibble::as_tibble() |>
    dplyr::select(-geometry) |>
    dplyr::left_join(
      stream_points |> dplyr::select(ID, link_id),
      by = c("ID", "link_id")
    ) |>
    sf::st_as_sf()

  not_snapped <- is.na(snapped$link_id)
  if (any(not_snapped)) {
    failed_ids <- snapped[[site_id_col]][not_snapped]
    msg <- paste0("Could not snap: ", paste(failed_ids, collapse = ", "))
    if (break_on_noSnap) cli::cli_abort("{msg}") else cli::cli_warn("{msg}")
  }

  snapped |>
    dplyr::filter(!is.na(link_id)) |>
    dplyr::select(tidyselect::any_of(site_id_col), tidyselect::everything()) |>
    dplyr::group_by(ID) |>
    dplyr::summarise(dplyr::across(
      tidyselect::everything(),
      ~ utils::head(., 1)
    )) |>
    dplyr::ungroup()
}

#' Split the links at the cells that sites snapped to
#'
#' A link with sites is cut below each of them. The piece at the downstream
#' end keeps the link's ID; the pieces above get it with a decimal that counts
#' the sites from the downstream end (`10.1`, `10.2`; `10.01` when the link has
#' 10 sites or more), so the outlet of a link with a decimal ID is a sampling
#' point.
#'
#' @param snapped Result of `.snap_points_to_streams()`.
#' @return `stream_points` with the new `link_id`s, the site ID column (`NA`
#'   except at the sites' cells), and the `link_class` and `link_type` of a
#'   sample point at those cells.
#' @noRd
.split_links_at_points <- function(stream_points, snapped, site_id_col) {
  marked <- stream_points
  at_site <- marked$ID %in% snapped$ID
  marked$link_class[at_site] <- .link_class_sample_point
  marked$link_type[at_site] <- .link_types[.link_class_sample_point]

  # The cells of the sites, numbered along their link from its downstream end
  site_cells <- marked |>
    dplyr::left_join(
      snapped |>
        tibble::as_tibble() |>
        dplyr::select(ID, tidyselect::any_of(site_id_col)),
      by = "ID"
    ) |>
    dplyr::filter(!is.na(!!rlang::sym(site_id_col))) |>
    dplyr::group_by(link_id) |>
    dplyr::arrange(link_id, dplyr::desc(USChnLn_Fr)) |>
    dplyr::mutate(
      link_id_new = dplyr::row_number(),
      link_id_new = formatC(
        link_id_new,
        width = nchar(max(link_id_new)),
        format = "d",
        flag = 0
      ),
      link_id_new = as.numeric(paste0(link_id, ".", link_id_new))
    )

  # Every cell takes the ID of the first site cell at or below it on its
  # link, or the link's own ID when there is none
  stream_points |>
    dplyr::filter(!ID %in% site_cells$ID) |>
    dplyr::bind_rows(site_cells) |>
    dplyr::group_by(link_id) |>
    dplyr::arrange(link_id, dplyr::desc(USChnLn_Fr)) |>
    dplyr::mutate(
      link_id_new = dplyr::case_when(
        dplyr::row_number() == 1 & is.na(link_id_new) ~ link_id,
        TRUE ~ link_id_new
      )
    ) |>
    tidyr::fill(link_id_new, .direction = "down") |>
    dplyr::select(-link_id) |>
    dplyr::rename(link_id = link_id_new) |>
    dplyr::select(link_id, tidyselect::everything()) |>
    dplyr::ungroup() |>
    dplyr::arrange(ID)
}

#' `link_lngth` after links were split at sampling points
#'
#' Each piece of a split link gets its own length. Its cells carry the length
#' of the whole original link (read from `link_lngth.tif` before the split),
#' which [generate_pdist()] would count once per piece. A link's length is the
#' sum of the D8 steps out of its cells (as WhiteboxTools measures it), so the
#' pieces add up to the original link's length, and a piece of a single cell
#' has the length of its one step.
#'
#' @return `link_lngth` of every stream point: recomputed for the pieces of
#'   split links, unchanged for the others.
#' @noRd
.split_link_lengths <- function(stream_points, d8) {
  original_link <- floor(stream_points$link_id)
  is_piece <- stream_points$link_id != original_link
  in_split_link <- original_link %in% unique(original_link[is_piece])

  step <- .d8_step_length(
    terra::extract(
      d8,
      terra::vect(sf::st_geometry(stream_points[in_split_link, ]))
    )[, 2],
    terra::res(d8)
  )
  piece <- as.character(stream_points$link_id[in_split_link])
  piece_length <- tapply(step, piece, sum)

  link_lngth <- stream_points$link_lngth
  link_lngth[in_split_link] <- as.numeric(piece_length[piece])
  link_lngth
}

#' Stream lines of the links after the split at sampling points
#'
#' The stream cells are rasterised by their new links and vectorised again.
#'
#' WhiteboxTools stores the raster as single precision numbers, which do not
#' tell the IDs of the pieces of a link apart once the IDs are large (140000.01
#' and 140000.02 are the same number). So the cells are rasterised by the
#' position of their ID among the sorted IDs (1, 2, 3, ...; whole numbers are
#' exact in single precision up to about 16.7 million), and the lines are given
#' the IDs at those positions.
#' @return `sf` lines with `link_id`.
#' @noRd
.vectorise_split_links <- function(stream_points, temp_dir, crs) {
  cells_file <- file.path(temp_dir, "all_points.shp")
  link_raster <- file.path(temp_dir, "new_stream_layer.tif")

  link_ids <- sort(unique(stream_points$link_id))
  stream_points |>
    dplyr::arrange(link_id) |>
    dplyr::transmute(link_idx = match(link_id, link_ids)) |>
    terra::vect() |>
    terra::writeVector(cells_file)
  whitebox::wbt_vector_points_to_raster(
    input = cells_file,
    output = link_raster,
    field = "link_idx",
    assign = "last",
    nodata = TRUE,
    base = file.path(temp_dir, "dem_final.tif")
  )
  lines <- .vectorise_links(link_raster, file.path(temp_dir, "dem_d8.tif"), crs)
  lines$link_id <- link_ids[round(lines$link_id)]
  lines
}

#' The outlet cell of every link
#'
#' @return The row of `stream_points` at the downstream end of each link: the
#'   link's attributes, at the point where it ends.
#' @noRd
.link_outlets <- function(stream_points) {
  stream_points |>
    dplyr::group_by(link_id) |>
    dplyr::filter(USChnLn_Fr == max(USChnLn_Fr)) |>
    dplyr::ungroup()
}

#' The links directly upstream and downstream of every link
#'
#' The last cell of a link drains, under the D8 pointer, into the first cell
#' of the link below it. Those steps from one link into another are all there
#' is to know: read forwards they give each link's downstream link, read
#' backwards the links upstream of it.
#'
#' @param stream_points `sf` points, one per stream cell, with `link_id` and
#'   `trib_id`.
#' @param d8 `SpatRaster`: whitebox D8 pointer.
#' @return `list(upstream, downstream)`: tibbles with `link_id`, `trib_id` and
#'   the neighbours' IDs in `ustrib_id1`, `ustrib_id2`, ..., `uslink_id1`, ...
#'   (several links can flow into one) and `dstrib_id1`, `dslink_id1`. Links
#'   without a neighbour on a side have no row in that table.
#' @noRd
.adjacent_links <- function(stream_points, d8) {
  cell <- terra::cells(d8, terra::vect(stream_points))[, 2]
  drains_to <- .d8_downstream_index(cell, d8)

  steps <- tibble::tibble(
    from_cell = cell,
    from_link = stream_points$link_id,
    from_trib = stream_points$trib_id,
    to_cell = cell[drains_to],
    to_link = stream_points$link_id[drains_to],
    to_trib = stream_points$trib_id[drains_to]
  )
  between_links <- dplyr::filter(steps, !is.na(to_cell), from_link != to_link)

  # Links that flow into the same link are numbered by the position of their
  # last cell (row by row from the top left), as are the tables' rows
  upstream <- between_links |>
    dplyr::arrange(to_cell, from_cell) |>
    dplyr::select(
      link_id = to_link,
      trib_id = to_trib,
      ustrib_id = from_trib,
      uslink_id = from_link
    ) |>
    dplyr::group_by(link_id, trib_id) |>
    dplyr::mutate(nth = dplyr::row_number()) |>
    dplyr::ungroup() |>
    tidyr::pivot_wider(
      id_cols = c(link_id, trib_id),
      names_from = nth,
      names_sep = "",
      values_from = c(ustrib_id, uslink_id)
    )

  downstream <- between_links |>
    dplyr::arrange(from_cell) |>
    dplyr::transmute(
      link_id = from_link,
      trib_id = from_trib,
      dstrib_id1 = to_trib,
      dslink_id1 = to_link
    )

  list(upstream = upstream, downstream = downstream)
}
