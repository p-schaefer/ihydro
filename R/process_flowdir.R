#' Process flow direction/accumulation and extract streams from DEM
#'
#' Produces D8 flow direction, flow accumulation, and stream extraction rasters
#' from a DEM, storing everything in a GeoPackage.
#'
#' @details
#' If `burn_streams` is specified:
#' - with `burn_slope_depth` and `burn_slope_dist`, then a gradual slope of
#' `burn_slope_depth` (map depth units) over `burn_slope_dist` meters is applied
#' to directing surface flows to the nearest `burn_streams`.
#' - with `burn_depth`, then the dem covered by the supplied stream lines is depressed
#' into the landscape by `burn_depth` meters.
#' - [whitebox::wbt_feature_preserving_smoothing] is applied
#' - if `stream_keep_thresh` is provided, `dem_streams_d8_sub` keeps only the
#'  DEM-derived streams that follow `burn_streams`. Each stream link of
#'  `dem_streams_d8` is cut into pieces of about `chunk_size` meters. A piece's
#'  overlap is the share of its `stream_keep_dembuff` buffer that lies inside the
#'  `stream_keep_burnbuff` buffer of `burn_streams`. Each link is then trimmed
#'  from its upstream end up to the first piece whose overlap exceeds
#'  `stream_keep_thresh`, and that piece and everything downstream of it on the
#'  link are kept. Links without such a piece are dropped. (This option should
#'  only be used if `burn_streams` is considered highly accurate, and is burned
#'  into the DEM deeply enough that extracted streams closely align.)
#'  Dropping a link *between* two kept ones cuts the network: the kept part
#'  above the gap ends without a downstream link, although its water still
#'  reaches the link below. Catchments built from the network then miss the
#'  area above the gap. `stream_keep_fill = TRUE` prevents this by keeping the
#'  D8 flow path downstream of every kept stream cell; alternatively,
#'  [generate_vectors()] can reconnect the links across the gaps
#'  (`reconnect_gaps = TRUE`). See `stream_keep_connect` in
#'  [process_hydrology()].
#'
#' `depression_corr` can apply
#' filling [whitebox::wbt_fill_depressions()] or breaching
#' [whitebox::wbt_breach_depressions()] to enforce flow from internal pit cells.
#'
#' @param dem Character path, `SpatRaster`, or `PackedSpatRaster` for a DEM.
#' @param threshold Integer. Flow accumulation threshold for stream initiation.
#' @param burn_streams Optional stream layer to burn into the DEM.
#' @param burn_depth Numeric burn depth in map elevation units (default `NULL`).
#' @param stream_keep_thresh Numeric in (0, 1], or `NULL` (default, keep all
#'   DEM-derived streams). Minimum proportion of a DEM-derived stream piece
#'   that must lie within `stream_keep_burnbuff` of `burn_streams` (see
#'   Details in [process_flowdir()]).
#' @param chunk_size Numeric, in meters (default 250). Only used with
#'   `stream_keep_thresh`: each DEM-derived stream link is cut into pieces of
#'   about this length before its overlap with `burn_streams` is measured.
#'   Smaller pieces trim links more precisely but take longer.
#' @param stream_keep_burnbuff Numeric, in meters (default 25). Only used with
#'   `stream_keep_thresh`: half-width of the buffer (flat ends) around
#'   `burn_streams` that a DEM-derived stream must fall into to count as
#'   overlapping. Larger values tolerate more positional error in
#'   `burn_streams`.
#' @param stream_keep_dembuff Numeric, in meters (default 1). Only used with
#'   `stream_keep_thresh`: half-width of the buffer (flat ends) drawn around
#'   each DEM-derived stream piece; its share inside the `burn_streams` buffer
#'   is the piece's overlap.
#' @param stream_keep_fill Logical (default `FALSE`). Only used with
#'   `stream_keep_thresh`: also keep every stream cell downstream (by D8) of a
#'   kept stream cell, so that trimming cannot cut the network into separate
#'   parts. The stretches added this way do not follow `burn_streams`. See
#'   Details.
#' @param burn_slope_dist Numeric burn slope width in meters (default `NULL`).
#' @param burn_slope_depth Numeric burn slope depth in map elevation units (default `NULL`).
#' @param min_length Numeric. Minimum tributary length in meters; shorter 1st-order
#'   tributaries are removed.
#' @param depression_corr `NULL`, `"fill"` [whitebox::wbt_fill_depressions()], or `"breach"` [whitebox::wbt_breach_depressions()].
#' @param output_filename Character path ending in `.gpkg`.
#' @param return_products Logical. Return raster products in addition to the
#'   file path?
#' @param temp_dir Character directory for temporary files.
#' @param compress Logical. Compress output rasters?
#' @param verbose Logical.
#'
#' @return An object of class `ihydro`.
#' The contained rasters are:
#' - `dem_raw`: the input DEM.
#' - `dem_final`: the final DEM after burning and depression correction.
#' - `dem_d8`: D8 flow direction pointer raster.
#' - `dem_accum_d8`: D8 flow accumulation in number of upstream cells.
#' - `dem_accum_d8_sca`: D8 flow accumulation in upstream contributing area (SCA).
#' - `dem_streams_d8`: D8-derived stream raster based on the specified flow accumulation threshold.
#' - `dem_streams_d8_sub`: Subset of dem_streams_d8 which meet minimum stream_keep_thresh.
#' If `return_products` is `TRUE`, the returned `ihydro` object will also include the above rasters as `SpatRaster` objects for immediate use in R. Otherwise, only file paths are included and temporary files are cleaned up.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Example usage
#' tdir <- tempdir()
#'
#' ex_dem <- ex_data("elev_ned_30m.tif")
#' ex_streams <- ex_data("streams.shp")
#' output_gpkg <- file.path(tdir, "output.gpkg")
#'
#' ihydro_obj <- ihydro::process_flowdir(
#'    dem = ex_dem,
#'    threshold = 1000,
#'    burn_streams = ex_streams,
#'    burn_depth = 5,
#'    burn_slope_dist = 250,
#'    burn_slope_depth = 5,
#'    min_length = 3,
#'    depression_corr = "breach",
#'    output_filename = output_gpkg,
#'    return_products = TRUE,
#'    verbose = TRUE
#' )
#'
#' ihydro::ihydro_layers(ihydro_obj, n = Inf)
#'
#' flow_accumulation <- ihydro::read_ihydro(ihydro_obj, "dem_accum_d8")
#' terra::plot(log10(flow_accumulation), main = "D8 Flow Accumulation")
#' }
#'
process_flowdir <- function(
  dem,
  threshold,
  burn_streams = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  stream_keep_fill = FALSE,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  min_length = NULL,
  depression_corr = c(NULL, "fill", "breach"),
  output_filename,
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
) {
  # ── Validation ────────────────────────────────────────────────────────────
  if (!is.integer(threshold)) {
    if (as.integer(threshold) != threshold) {
      cli::cli_alert_info("{.arg threshold} was converted to an integer.")
    }
    threshold <- as.integer(threshold)
  }
  if (
    !is.null(burn_streams) && (is.null(burn_depth) && is.null(burn_slope_depth))
  ) {
    cli::cli_abort(
      "{.arg burn_depth} and/or {.arg burn_slope_depth} must be provided when {.arg burn_streams} is present"
    )
  }
  if (!is.null(burn_streams)) {
    if (!is.null(burn_depth) && !is.numeric(burn_depth)) {
      cli::cli_abort("{.arg burn_depth} must be numeric.")
    }
    if (!is.null(burn_slope_dist) && !is.numeric(burn_slope_dist)) {
      cli::cli_abort("{.arg burn_slope_dist} must be numeric.")
    }
    if (!is.null(burn_slope_depth) && !is.numeric(burn_slope_depth)) {
      cli::cli_abort("{.arg burn_slope_depth} must be numeric.")
    }
    if (!is.null(stream_keep_thresh) && !is.numeric(stream_keep_thresh)) {
      cli::cli_abort("{.arg stream_keep_thresh} must be numeric.")
    }
    if (
      !is.null(stream_keep_thresh) &&
        (stream_keep_thresh <= 0 | stream_keep_thresh > 1)
    ) {
      cli::cli_abort("{.arg stream_keep_thresh} must be > 0 and <= 1")
    }
    if (
      !is.null(stream_keep_thresh) &&
        (!is.numeric(stream_keep_burnbuff) | !is.numeric(stream_keep_dembuff))
    ) {
      cli::cli_abort(
        "{.arg stream_keep_burnbuff} and {.arg stream_keep_dembuff} must be numeric"
      )
    }
  }

  if (!is.null(min_length) && !is.numeric(min_length)) {
    cli::cli_abort("{.arg min_length} must be numeric.")
  }
  if (!isTRUE(stream_keep_fill) && !isFALSE(stream_keep_fill)) {
    cli::cli_abort(
      "{.arg stream_keep_fill} must be {.code TRUE} or {.code FALSE}."
    )
  }
  if (!is.logical(return_products)) {
    cli::cli_abort(
      "{.arg return_products} must be {.code TRUE} or {.code FALSE}."
    )
  }
  if (!is.logical(compress)) {
    cli::cli_abort("{.arg compress} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.logical(verbose)) {
    cli::cli_abort("{.arg verbose} must be {.code TRUE} or {.code FALSE}.")
  }

  output_filename <- normalizePath(output_filename, mustWork = FALSE)
  if (!grepl("\\.gpkg$", output_filename)) {
    cli::cli_abort("{.arg output_filename} must end in {.val .gpkg}.")
  }
  if (file.exists(output_filename)) {
    cli::cli_abort("{.arg output_filename} already exists.")
  }

  temp_dir <- .ensure_temp_dir(temp_dir)
  # returned products can still reference files in temp_dir
  on.exit(if (!isTRUE(return_products)) .cleanup_temp_dir(temp_dir), add = TRUE)
  depression_corr <- match.arg(depression_corr)

  out_dir <- dirname(output_filename)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  if (normalizePath(out_dir) == temp_dir) {
    cli::cli_abort("{.arg output_filename} must not be inside {.arg temp_dir}.")
  }

  # ── Configure tools ──────────────────────────────────────────────────────
  old_tool_opts <- .snapshot_tool_options()
  on.exit(.restore_tool_options(old_tool_opts), add = TRUE)
  whitebox::wbt_options(
    exe_path = whitebox::wbt_exe_path(),
    verbose = verbose > 2,
    wd = temp_dir,
    compress_rasters = compress
  )
  terra::terraOptions(verbose = verbose > 3, tempdir = temp_dir)

  gdal_arg <- if (compress) "COMPRESS=NONE" else NULL

  # ── Load and write DEM ──────────────────────────────────────────────────
  dem <- process_input(dem, working_dir = temp_dir)
  if (!inherits(dem, "SpatRaster")) {
    cli::cli_abort("{.arg dem} must resolve to a {.cls SpatRaster}.")
  }
  target_crs <- terra::crs(dem)
  names(dem) <- "Elevation"
  terra::writeRaster(
    dem,
    file.path(temp_dir, "dem_final.tif"),
    overwrite = TRUE,
    gdal = gdal_arg,
    datatype = "FLT4S"
  )
  terra::writeRaster(
    dem,
    file.path(temp_dir, "dem_raw.tif"),
    overwrite = TRUE,
    gdal = gdal_arg,
    datatype = "FLT4S"
  )

  # ── Optional stream burning ──────────────────────────────────────────────
  if (
    !is.null(burn_streams) && (!is.null(burn_depth) | is.null(burn_slope_depth))
  ) {
    if (verbose) {
      cli::cli_alert_info("Burning Streams into DEM")
    }

    burn_dem(
      dem,
      burn_streams,
      burn_depth,
      burn_slope_dist,
      burn_slope_depth,
      target_crs,
      temp_dir,
      gdal_arg
    )
  }

  # ── Depression correction ────────────────────────────────────────────────
  if (!is.null(depression_corr)) {
    if (verbose) {
      cli::cli_alert_info("Hydrologically conditioning DEM")
    }

    switch(
      depression_corr,
      fill = whitebox::wbt_fill_depressions(
        dem = "dem_final.tif",
        output = "dem_final.tif"
      ),
      breach = whitebox::wbt_breach_depressions(
        dem = "dem_final.tif",
        output = "dem_final.tif",
        fill_pits = TRUE
      )
    )
  }

  # ── D8 processing ───────────────────────────────────────────────────────
  if (verbose) {
    cli::cli_alert_info("Generating D8 pointer")
  }
  whitebox::wbt_d8_pointer(dem = "dem_final.tif", output = "dem_d8.tif")

  if (verbose) {
    cli::cli_alert_info("Generating D8 flow accumulation")
  }
  whitebox::wbt_d8_flow_accumulation(
    input = "dem_d8.tif",
    output = "dem_accum_d8.tif",
    out_type = "cells",
    pntr = TRUE
  )
  whitebox::wbt_d8_flow_accumulation(
    input = "dem_d8.tif",
    output = "dem_accum_d8_sca.tif",
    out_type = "sca",
    pntr = TRUE
  )

  # ── Stream extraction ───────────────────────────────────────────────────
  if (verbose) {
    cli::cli_alert_info("Extracting streams")
  }
  whitebox::wbt_extract_streams(
    flow_accum = "dem_accum_d8.tif",
    output = "dem_streams_d8.tif",
    threshold = threshold
  )
  if (!is.null(min_length)) {
    if (verbose) {
      cli::cli_alert_info("Trimming short streams")
    }
    fr <- file.rename(
      file.path(temp_dir, "dem_streams_d8.tif"),
      file.path(temp_dir, "dem_streams_d8_totrim.tif")
    )
    whitebox::wbt_remove_short_streams(
      d8_pntr = "dem_d8.tif",
      streams = "dem_streams_d8_totrim.tif",
      output = "dem_streams_d8.tif",
      min_length = min_length
    )
  }

  # ── Only keep DEM streams that align with  burn_streams ─────────────────

  if (is.null(stream_keep_thresh)) {
    dem_streams_d8_sub <- terra::rast(file.path(temp_dir, "dem_streams_d8.tif"))
    names(dem_streams_d8_sub) <- "dem_streams_d8_sub"

    terra::writeRaster(
      dem_streams_d8_sub,
      file.path(temp_dir, "dem_streams_d8_sub.tif"),
      overwrite = TRUE
    )
  } else {
    if (verbose) {
      cli::cli_alert_info("Trimming DEM streams to match burn_streams")
    }

    res <- terra::res(dem)[[1]]

    ls <- sf::st_sfc(sf::st_linestring(rbind(c(0, 0), c(0, 1))))
    sf::st_crs(ls) <- sf::st_crs(target_crs)

    # One buffer per burn line. They are not unioned: each DEM piece is later
    # intersected only with the buffers it touches (see .burn_overlap()).
    burn_buf <- process_input(
      burn_streams,
      align_to = ls
    ) |>
      sf::st_as_sf() |>
      sf::st_geometry() |>
      sf::st_buffer(
        units::as_units(stream_keep_burnbuff, "m"),
        endCapStyle = "FLAT"
      )

    whitebox::wbt_stream_link_identifier(
      d8_pntr = "dem_d8.tif",
      streams = "dem_streams_d8.tif",
      output = "dem_streams_d8_link.tif"
    )

    whitebox::wbt_raster_streams_to_vector(
      "dem_streams_d8_link.tif",
      "dem_d8.tif",
      "dem_streams_d8_link.shp"
    )

    dem_lines_base0 <- sf::read_sf(
      file.path(temp_dir, "dem_streams_d8_link.shp")
    ) |>
      sf::st_set_crs(sf::st_crs(target_crs)) |>
      tibble::as_tibble() |>
      dplyr::mutate(
        geometry_split = sf::st_line_sample(
          geometry,
          density = units::as_units(chunk_size, "m")
        )
      ) |>
      dplyr::mutate(
        # Each line is snapped to its own sample points in the worker. (A
        # vectorised st_snap() here would snap every line to the sample points
        # of all lines: quadratic, and it moves vertices onto neighbouring
        # lines' points.)
        geometry = furrr::future_map2(
          geometry,
          geometry_split,
          .options = furrr::furrr_options(seed = NULL),
          ~ {
            if (sf::st_is_empty(.y)) {
              parent_line <- sf::st_coordinates(.x)[, 1:2]
              parent_line <- sf::st_linestring(parent_line)
              parent_line <- tibble::tibble(
                geometry = sf::st_as_sfc(list(parent_line))
              )
              parent_line <- sf::st_as_sf(parent_line)
              sf::st_crs(parent_line) <- sf::st_crs(target_crs)
              return(parent_line)
            }
            .x <- sf::st_snap(.x, .y, sqrt(res))
            parent_line <- sf::st_coordinates(.x)[, 1:2]
            parent_line <- data.frame(matrix(parent_line, ncol = 2, byrow = F))
            snap_point <- sf::st_coordinates(.y)[, 1:2]
            snap_point <- data.frame(matrix(snap_point, ncol = 2, byrow = F))
            parent_index <- list()
            for (i in 1:nrow(snap_point)) {
              parent_index[[length(parent_index) + 1]] <- apply(
                parent_line,
                1,
                function(x) all(x == snap_point[i, ])
              )
            }
            parent_index <- sapply(parent_index, which)
            parent_index <- rep(parent_index, each = 2)
            if (head(parent_index, 1) != 1) {
              parent_index <- c(1, parent_index)
            } else {
              parent_index <- c(1, parent_index[parent_index != 1])
            }
            if (tail(parent_index, 1) != nrow(parent_line)) {
              parent_index <- c(parent_index, nrow(parent_line))
            } else {
              parent_index <- c(
                parent_index[parent_index != nrow(parent_line)],
                nrow(parent_line)
              )
            }
            parent_index <- split(
              parent_index,
              rep(1:floor(length(parent_index) / 2), each = 2)
            )

            parent_line <- lapply(
              parent_index,
              function(x) {
                as.matrix(parent_line[x[[1]]:x[[2]], 1:2])
              }
            )
            parent_line <- lapply(parent_line, sf::st_linestring)
            parent_line <- tibble::tibble(geometry = sf::st_as_sfc(parent_line))
            parent_line <- sf::st_as_sf(parent_line)
            sf::st_crs(parent_line) <- sf::st_crs(target_crs)
            return(parent_line)
          }
        )
      ) |>
      dplyr::select(-geometry_split) |>
      tidyr::unnest(geometry) |>
      dplyr::group_by(STRM_VAL) |>
      dplyr::mutate(sub_grp = 1:dplyr::n()) |>
      dplyr::group_by(STRM_VAL, sub_grp) |>
      sf::st_as_sf()

    # Each (STRM_VAL, sub_grp) group is a single piece, so buffer the pieces
    # directly, and compute the share of each buffer inside the burn buffers.
    dem_buf <- sf::st_buffer(
      sf::st_geometry(dem_lines_base0),
      units::as_units(stream_keep_dembuff, "m"),
      endCapStyle = "FLAT"
    )

    intersect_pct <- dem_lines_base0 |>
      sf::st_drop_geometry() |>
      dplyr::ungroup() |>
      dplyr::select(STRM_VAL, sub_grp) |>
      dplyr::mutate(intersect_area = .burn_overlap(dem_buf, burn_buf)) |>
      # Pieces that do not touch any burn buffer have no row, as before
      dplyr::filter(!is.na(intersect_area))

    intersect_thres <- intersect_pct |>
      dplyr::group_by(STRM_VAL) |>
      dplyr::mutate(keep = intersect_area > stream_keep_thresh) |>
      dplyr::mutate(
        max_keep = dplyr::case_when(
          all(!keep) ~ 0,
          T ~ suppressWarnings(min(which(keep)))
        )
      ) |>
      dplyr::mutate(keep = sub_grp >= max_keep) |>
      dplyr::ungroup()

    dem_lines <- dem_lines_base0 |>
      dplyr::left_join(intersect_thres, by = c("STRM_VAL", "sub_grp")) |>
      dplyr::filter(keep) |>
      dplyr::select(STRM_VAL) |>
      dplyr::mutate(STRM_VAL = 1)

    tstrm2 <- tempfile(fileext = ".shp")
    sf::write_sf(dem_lines, tstrm2)

    whitebox::wbt_rasterize_streams(
      streams = tstrm2,
      base = "dem_d8.tif",
      ,
      output = "dem_streams_d8_s.tif"
    )

    dem_lines <- terra::rast(file.path(temp_dir, "dem_streams_d8_s.tif"))
    dem_streams_full <- terra::rast(file.path(temp_dir, "dem_streams_d8.tif"))

    # Re-rasterising the kept lines can mark a few cells beside the D8 network
    # (at diagonal steps). They form stray one- or two-cell links that drain
    # nowhere, so keep only cells of dem_streams_d8.
    dem_lines <- terra::mask(dem_lines, dem_streams_full)

    if (stream_keep_fill) {
      filled <- .d8_fill_downstream(
        kept = dem_lines,
        streams = dem_streams_full,
        d8 = terra::rast(file.path(temp_dir, "dem_d8.tif"))
      )
      dem_lines <- filled$rast
      if (verbose) {
        cli::cli_alert_info(
          "stream_keep_fill: added {filled$n_added} stream cell{?s} downstream of kept streams"
        )
      }
    }

    names(dem_lines) <- "dem_streams_d8_sub"
    terra::writeRaster(
      dem_lines,
      file.path(temp_dir, "dem_streams_d8_sub.tif"),
      overwrite = TRUE
    )
  }

  # ── Write outputs to GeoPackage ─────────────────────────────────────────
  raster_files <- c(
    "dem_raw.tif",
    "dem_final.tif",
    "dem_d8.tif",
    "dem_accum_d8.tif",
    "dem_accum_d8_sca.tif",
    "dem_streams_d8.tif",
    "dem_streams_d8_sub.tif"
  )

  # Write DEM extent polygon
  dem_extent <- terra::rast(file.path(temp_dir, raster_files[1]))
  dem_extent |>
    terra::ext() |>
    terra::as.polygons(crs = terra::crs(dem_extent)) |>
    sf::st_as_sf() |>
    sf::write_sf(
      output_filename,
      layer = "DEM_Extent",
      append = TRUE,
      delete_layer = FALSE,
      delete_dsn = FALSE
    )

  if (verbose) {
    cli::cli_alert_info("Writing rasters to GeoPackage")
  }
  for (f in raster_files) {
    r <- terra::rast(file.path(temp_dir, f))
    .write_raster_gpkg(r, output_filename)
  }

  # ── Return ──────────────────────────────────────────────────────────────
  output <- list(outfile = output_filename)

  if (return_products) {
    rast_list <- lapply(
      stats::setNames(raster_files, raster_files),
      function(f) terra::wrap(terra::rast(file.path(temp_dir, f)))
    )
    output <- c(output, rast_list)
  } else {
    clean_temp_files(temp_dir)
  }

  structure(output, class = "ihydro")
}


# ── Internal helpers ──────────────────────────────────────────────────────────

#' Burn streams into DEM with graduated buffering
#' @noRd
burn_dem <- function(
  dem,
  burn_streams,
  burn_depth,
  burn_slope_dist,
  burn_slope_depth,
  target_crs,
  temp_dir,
  gdal_arg
) {
  bbox <- terra::as.polygons(terra::ext(dem), crs = target_crs)
  resol <- terra::res(dem)[[1]]
  resol <- sqrt(resol)

  if (is.null(burn_slope_dist)) {
    burn_slope_dist <- Inf
  }
  if (is.null(burn_slope_depth)) {
    burn_slope_depth <- 0
  } else {
    burn_slope_depth <- abs(burn_slope_depth)
  }
  if (is.null(burn_depth)) {
    burn_depth <- 0
  } else {
    burn_depth <- abs(burn_depth)
  }

  burn_streams <- process_input(
    burn_streams,
    align_to = terra::as.lines(
      terra::vect(
        "POLYGON ((0 -5, 10 0, 10 -10, 0 -5))",
        crs = target_crs
      )
    ),
    clip_region = bbox,
    working_dir = temp_dir
  )
  burn_streams <- burn_streams[, 1]

  rast_streams <- process_input(
    burn_streams[, 1],
    align_to = dem,
    working_dir = temp_dir
  )

  rast_streams <- terra::mask(dem, burn_streams, updatevalue = NA)
  rast_streams[!is.na(rast_streams)] <- 1

  dem_final <- dem
  if (burn_slope_depth != 0) {
    rast_streams[is.na(rast_streams)] <- 0

    terra::writeRaster(
      rast_streams,
      file.path(temp_dir, "stream_temp.tif"),
      overwrite = TRUE,
      datatype = "FLT4S"
    )

    whitebox::wbt_euclidean_distance(
      input = file.path(temp_dir, "stream_temp.tif"),
      output = file.path(temp_dir, "stream_ds_dist.tif"),
      verbose_mode = FALSE
    )

    rast_streams[rast_streams != 1] <- NA

    rast_streams <- terra::buffer(rast_streams, width = burn_slope_dist)
    rast_streams <- as.numeric(rast_streams)
    rast_streams[rast_streams == 0] <- NA

    ds_dist <- terra::rast(file.path(temp_dir, "stream_ds_dist.tif"))
    ds_dist <- ds_dist * rast_streams

    max_dist <- unlist(
      terra::global(ds_dist, "max", na.rm = T),
      use.names = FALSE
    )
    if (max_dist == 0) {
      cli::cli_abort(
        "{.arg burn_slope_dist} is too small for the supplied dem."
      )
    }
    ds_dist <- (ds_dist - max_dist) / max_dist
    ds_dist[is.na(ds_dist)] <- 0
    ds_dist <- ds_dist * burn_slope_depth

    dem_final <- dem_final + ds_dist
  }

  if (burn_depth != 0) {
    sr1 <- terra::mask(
      dem_final,
      burn_streams |>
        sf::st_as_sf() |>
        sf::st_buffer(resol * 3) |>
        terra::vect()
    )
    dem_final[!is.na(sr1)] <- sr1 - ceiling(burn_depth / 3)
    sr1 <- terra::mask(
      dem_final,
      burn_streams |>
        sf::st_as_sf() |>
        sf::st_buffer(resol * 2) |>
        terra::vect()
    )
    dem_final[!is.na(sr1)] <- sr1 - ceiling(burn_depth / 3)
    sr1 <- terra::mask(
      dem_final,
      burn_streams |>
        sf::st_as_sf() |>
        sf::st_buffer(resol * 1) |>
        terra::vect()
    )
    dem_final[!is.na(sr1)] <- sr1 - ceiling(burn_depth / 3)
  }

  terra::writeRaster(
    dem_final,
    file.path(temp_dir, "dem_final.tif"),
    overwrite = TRUE,
    gdal = gdal_arg,
    datatype = "FLT4S"
  )

  whitebox::wbt_feature_preserving_smoothing(
    dem = "dem_final.tif",
    output = "dem_final.tif"
  )

  return(NULL)
}

#' Remove temporary files (non-destructively)
#' @noRd
clean_temp_files <- function(temp_dir) {
  files <- list.files(temp_dir, full.names = TRUE, recursive = TRUE)
  suppressWarnings(file.remove(files))
}

#' Share of each polygon that lies inside the union of other polygons
#'
#' For each `x[i]`, returns `area(x[i] ∩ union(y)) / area(x[i])`, or `NA` when
#' `x[i]` touches no `y`. The union is never formed: `x[i]` is intersected
#' only with the `y` it touches (found with a spatial index), and only those
#' pieces are unioned. This is the same value as intersecting with the union
#' of all `y`, but its cost grows with the number of pieces rather than with
#' their product, and it is split into tasks over the current future plan.
#'
#' @param x,y `sfc` polygons in the same projected CRS.
#' @param n_workers Number of tasks (default: workers in the current plan).
#' @return Numeric vector, one value per element of `x`.
#' @noRd
.burn_overlap <- function(x, y, n_workers = .n_workers()) {
  out <- rep(NA_real_, length(x))
  cand <- sf::st_intersects(x, y)
  hit <- which(lengths(cand) > 0L)
  if (length(hit) == 0L) {
    return(out)
  }

  # Contiguous batches: pieces of the same link (and nearby links) stay
  # together, so each task needs only the burn buffers near it
  n_batch <- min(length(hit), max(1L, as.integer(n_workers)))
  batches <- split(hit, ceiling(seq_along(hit) * n_batch / length(hit)))
  tasks <- lapply(batches, function(i) {
    j <- sort(unique(unlist(cand[i], use.names = FALSE)))
    list(x = x[i], y = y[j], cand = lapply(cand[i], match, j))
  })

  worker <- carrier::crate(function(task) {
    vapply(
      seq_along(task$x),
      function(k) {
        xi <- task$x[k]
        pieces <- sf::st_intersection(task$y[task$cand[[k]]], xi)
        if (length(pieces) == 0L) {
          return(0)
        }
        if (length(pieces) > 1L) {
          pieces <- sf::st_union(pieces)
        }
        sum(as.numeric(sf::st_area(pieces))) / as.numeric(sf::st_area(xi))
      },
      numeric(1)
    )
  })

  res <- if (n_batch > 1L) {
    furrr::future_map(
      tasks,
      worker,
      .options = furrr::furrr_options(
        globals = FALSE,
        # sf must be loaded before the worker subsets an sfc: without it,
        # `[` drops the sfc class on a fresh worker ("bad value")
        packages = "sf",
        seed = NULL,
        scheduling = 1L
      )
    )
  } else {
    lapply(tasks, worker)
  }

  out[unlist(batches, use.names = FALSE)] <- unlist(res, use.names = FALSE)
  out
}
