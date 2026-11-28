#' Prepare inverse distance weights
#'
#' Computes stream-targeted (iFLS, HAiFLS) and point-targeted (iFLO, HAiFLO)
#' inverse distance weights and stores them in a GeoPackage.
#' Stream-targeted weights are calculated for all stream links, while point-targeted
#' weights are calculated for a subset of target points (e.g., sample points) to save time and storage.
#' The function checks for existing weights in the output GeoPackage and only calculates missing ones.
#' It uses parallel processing to speed up the computation of point-targeted weights, which can be time-consuming.
#'
#' @details
#' The weighting layers follow the definitions of `hydroweight::hydroweight()`,
#' with distances measured along the D8 flow path of `dem_final` and
#' `inv()` = `inv_function`:
#' - **iFLS** = `inv(flow distance to the nearest stream cell)`.
#' - **HAiFLS** = `iFLS * (dem_accum_d8 + 1)`, with stream cells set to `NA`.
#' - **iFLO** = `inv(flow distance to the target's outlet)`, for the cells of
#'   the target's upstream subbasins (`NA` elsewhere).
#' - **HAiFLO** = `iFLO * (dem_accum_d8 + 1)`, with the outlet cell set to `NA`.
#'
#' Weight files made by ihydro 0.0.3 and earlier used a different (and for
#' many catchments wrong) iFLO/HAiFLO definition and should be rebuilt.
#'
#' Point-targeted (iFLO, HAiFLO) inverse distance weights are calculated and stored in unnested format,
#' meaning that weights for different target points may be stored in the same raster layer, if they do
#' not overlap. This allows for more efficient storage and retrieval of weights for specific target points
#' without having to load many layers.
#'
#' @param input An `ihydro` object.
#' @param output_filename Path of the GeoPackage to write the weights to. Must
#'   end in `.gpkg` and not exist yet.
#' @param sample_points Character vector of site IDs, or `NULL` for all.
#' @param link_id Character vector of link IDs, or `NULL`.
#' @param weighting_scheme Character vector of weighting schemes.
#' @param inv_function Inverse distance function.
#' @param return_products Logical. If `TRUE`, the weight rasters are also
#'   returned in the result.
#' @param mem_fraction Not used (terra manages memory for the windowed
#'   per-group computations); kept for compatibility.
#' @param temp_dir Temporary file directory. Removed at the end only if this
#'   call created it.
#' @param verbose Logical.
#'
#' @return An `ihydro` object pointing to the weight file.
#'
#' @export
#' @examples
#' \dontrun{
#' # Example usage
#'
#' future::plan(future::multisession(workers = 3))
#'
#' tdir <- tempdir()
#'
#' ex_dem <- ex_data("elev_ned_30m.tif")
#' ex_streams <- ex_data("streams.shp")
#' ex_points <- ex_data("sites_nc.shp")
#' output_gpkg <- file.path(tdir, "output.gpkg")
#'
#' # Process Hydrology
#' ihydro_obj <- ihydro::process_hydrology(
#'    dem = ex_dem,
#'    threshold = 1000,
#'    burn_streams = ex_streams,
#'    burn_depth = 5,
#'    burn_slope_dist = 250,
#'    burn_slope_depth = 5,
#'    min_length = 3,
#'    depression_corr = "breach",
#'    points = ex_points,
#'    site_id_col = "site_id",
#'    snap_distance = 150,
#'    break_on_noSnap = FALSE,
#'    pwise_dist = TRUE,
#'    pwise_all_links = TRUE,
#'    output_filename = output_gpkg,
#'    return_products = TRUE,
#'    verbose = TRUE
#' )
#'
#' # Prep Weights
#' weight_file <- file.path(tdir, "weights.gpkg")
#' ihydro_weights <- ihydro::prep_weights(
#'    input = ihydro_obj,
#'    output_filename = weight_file,
#'    sample_points = c("1", "25", "80"),
#'    link_id = c("100", "200", "800"),
#'    weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO"),
#'    inv_function = function(x) (x * 0.001 + 1)^-1,
#'    verbose = TRUE
#' )
#'
#' lookup_tbl <- ihydro::read_ihydro(ihydro_weights,"unnest_catchment")
#' weight_id <- dplyr::filter(lookup_tbl, link_id == "800")$unn_group
#'
#' weight_rast <- ihydro::read_ihydro(ihydro_weights, paste0("iFLO_unn_group", weight_id))
#'
#' terra::plot(weight_rast)
#'
#' }
#'

prep_weights <- function(
  input,
  output_filename,
  sample_points = NULL,
  link_id = NULL,
  weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  inv_function = function(x) (x * 0.001 + 1)^-1,
  return_products = FALSE,
  mem_fraction = 0.5,
  temp_dir = NULL,
  verbose = FALSE
) {
  .check_ihydro(input)

  if (!grepl("\\.gpkg$", output_filename)) {
    cli::cli_abort("{.arg output_filename} must end in {.val .gpkg}.")
  }
  if (file.exists(output_filename)) {
    cli::cli_abort("{.arg output_filename} already exists.")
  }

  weighting_scheme <- match.arg(weighting_scheme, several.ok = TRUE)

  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)

  old_tool_opts <- .snapshot_tool_options()
  on.exit(.restore_tool_options(old_tool_opts), add = TRUE)
  whitebox::wbt_options(
    exe_path = whitebox::wbt_exe_path(),
    verbose = verbose > 2
  )

  target_ids <- .target_id_fun(
    db_fp = input$outfile,
    sample_points = sample_points,
    link_id = link_id
  )

  # ── Write rasters to temp ───────────────────────────────────────────────
  if (verbose) {
    cli::cli_alert_info("Gathering necessary layers")
  }

  lyr_sel <- c("dem_accum_d8", "dem_final")
  target_S <- NULL
  target_O <- NULL

  n_cores <- .n_workers()

  for (lyr in lyr_sel) {
    targ_rast <- read_ihydro(input, lyr)
    if (lyr == "dem_final") {
      dem_crs <- terra::crs(targ_rast)

      if (any(grepl("iFLO", weighting_scheme))) {
        target_O <- dplyr::left_join(
          read_ihydro(input, "stream_links"),
          read_ihydro(input, "stream_links_attr"),
          by = "link_id"
        )

        target_O <- dplyr::filter(
          target_O,
          is.na(dstrib_id1)
        )

        dem_outline <- terra::clamp(targ_rast, 1, 1)
        dem_outline <- terra::as.polygons(dem_outline)
        dem_outline <- terra::as.lines(dem_outline)
        dem_outline <- terra::buffer(
          dem_outline,
          width = terra::res(targ_rast)[[1]] * 2
        )
        dem_outline <- sf::st_as_sf(dem_outline)

        target_O <- sf::st_filter(
          target_O,
          dem_outline
        )

        target_O <- target_O[, "link_id", drop = FALSE]
        target_O$link_id <- 1L

        sf::write_sf(
          target_O,
          file.path(temp_dir, paste0("target_O.shp"))
        )

        whitebox::wbt_vector_points_to_raster(
          input = file.path(temp_dir, paste0("target_O.shp")),
          output = file.path(temp_dir, paste0("target_O.tif")),
          base = file.path(temp_dir, paste0(lyr_sel[[1]], ".tif")),
          field = "link_id",
          verbose_mode = FALSE,
          compress_rasters = FALSE
        )
      }
    }
    if (lyr == "dem_accum_d8") {
      flow_accum <- terra::app(targ_rast, fun = function(x) x + 1)
    }

    terra::writeRaster(
      targ_rast,
      file.path(temp_dir, paste0(lyr, ".tif")),
      overwrite = TRUE,
      datatype = "FLT4S"
    )
  }

  # ── Generating Output ──────────────────────────────
  flow_accum |>
    terra::ext() |>
    terra::as.polygons(crs = terra::crs(flow_accum)) |>
    sf::st_as_sf() |>
    sf::write_sf(
      output_filename,
      layer = "DEM_Extent",
      append = TRUE,
      delete_layer = FALSE,
      delete_dsn = FALSE
    )

  # ── Stream-targeted weights (iFLS, HAiFLS) ──────────────────────────────
  if (any(grepl("iFLS", weighting_scheme))) {
    if (verbose) {
      cli::cli_alert_info("Preparing stream-targeted inverse distance weights")
    }

    target_S <- terra::writeRaster(
      read_ihydro(input, "dem_streams_d8_sub"),
      file.path(temp_dir, "dem_streams_d8_sub.tif"),
      overwrite = TRUE,
      datatype = "FLT4S",
      gdal = c("COMPRESS=NONE")
    )

    whitebox::wbt_downslope_distance_to_stream(
      dem = file.path(temp_dir, "dem_final.tif"),
      streams = file.path(temp_dir, "dem_streams_d8_sub.tif"),
      output = file.path(temp_dir, "wbt_dist_to_stream.tif"),
      verbose_mode = FALSE
    )

    iFLS <- terra::rast(file.path(temp_dir, "wbt_dist_to_stream.tif"))
    iFLS_inv <- terra::app(iFLS, fun = inv_function)
    terra::crs(iFLS_inv) <- dem_crs
    names(iFLS_inv) <- "iFLS"

    if ("iFLS" %in% weighting_scheme) {
      .write_raster_gpkg(iFLS_inv, output_filename)
    }

    if ("HAiFLS" %in% weighting_scheme) {
      HAiFLS_inv <- iFLS_inv * flow_accum
      HAiFLS_inv <- terra::mask(HAiFLS_inv, target_S, maskvalues = 1)
      names(HAiFLS_inv) <- "HAiFLS"
      .write_raster_gpkg(HAiFLS_inv, output_filename)
    }
  }

  # ── Outlet-targeted weights (iFLO, HAiFLO) ──────────────────────────────
  if (any(grepl("iFLO", weighting_scheme))) {
    if (verbose) {
      cli::cli_alert_info("Preparing outlet-targeted inverse distance weights")
    }

    dist_to_outlet_path <- file.path(temp_dir, "wbt_dist_to_outlet.tif")

    whitebox::wbt_downslope_distance_to_stream(
      dem = file.path(temp_dir, "dem_final.tif"),
      streams = file.path(temp_dir, "target_O.tif"),
      output = dist_to_outlet_path,
      verbose_mode = FALSE
    )

    unnest_catchment <- read_ihydro(input, "unnest_catchment") |>
      dplyr::group_by(unn_group) |>
      dplyr::filter(any(link_id %in% target_ids$link_id)) |>
      dplyr::ungroup()
    unnest_catchment$link_id <- as.character(unnest_catchment$link_id)

    o_plan <- .outlet_plan(
      db_fp = input$outfile,
      unnest_catchment = unnest_catchment,
      dist_to_outlet_path = dist_to_outlet_path,
      temp_dir = temp_dir
    )

    arg_list <- lapply(names(o_plan$groups), function(g) {
      list(
        unn_group = g,
        group = o_plan$groups[[g]]$table,
        outlet_xy = o_plan$groups[[g]]$outlet_xy,
        window = o_plan$groups[[g]]$window,
        temp_dir = temp_dir,
        dist_to_outlet_path = dist_to_outlet_path,
        subb_idx_path = o_plan$subb_idx_path,
        accum_path = file.path(temp_dir, "dem_accum_d8.tif"),
        inv_function = list(inv_function),
        weighting_scheme = list(weighting_scheme),
        n_cores = n_cores
      )
    })

    dem_ext <- terra::ext(flow_accum)
    write_group <- function(path) {
      rast_in <- terra::rast(path)
      terra::crs(rast_in) <- dem_crs
      for (ii in names(rast_in)) {
        .write_raster_gpkg(terra::extend(rast_in[[ii]], dem_ext), output_filename)
      }
      rm(rast_in)
      file.remove(path)
    }

    progressr::handlers(progressr::handler_cli(
      format = "{cli::pb_bar} {cli::pb_percent} | {cli::pb_eta_str}"
    ))
    progressr::with_progress(enable = verbose, {
      p <- progressr::progressor(steps = length(arg_list))
      arg_list <- lapply(arg_list, function(args) {
        args$progressor <- p
        args
      })
      # Each group is written to the GeoPackage (and its temporary file
      # removed) as soon as it is done, so at most about n_workers group files
      # exist at once.
      .run_rolling(
        arg_list,
        fun = .O_target_worker,
        n_workers = n_cores,
        on_value = write_group,
        packages = c("terra", "ihydro")
      )
    })
  }

  sf::write_sf(
    data.frame(
      inv_function = deparse(substitute(inv_function))
    ),
    output_filename,
    layer = "weight_meta",
    append = TRUE,
    delete_layer = FALSE,
    delete_dsn = FALSE
  )

  # ── Return ──────────────────────────────────────────────────────────────
  output <- list(outfile = output_filename)

  if (return_products) {
    rast_list <- lapply(
      setNames(weighting_scheme, weighting_scheme),
      function(x) read_ihydro(as_ihydro(output_filename), x)
    )
    output <- c(output, rast_list)
  }

  structure(output, class = "ihydro")
}


#' Plan the outlet-targeted (iFLO, HAiFLO) weights from subbasins
#'
#' Every cell of a catchment drains through the catchment's outlet, so its
#' flow distance to the outlet is its distance to the DEM-edge outlets minus
#' the outlet's own distance. The outlet's distance is the minimum over the
#' catchment's cells, i.e. the minimum over its upstream subbasins of each
#' subbasin's own minimum. This is the flow distance `hydroweight` measures to
#' `target_O`, and needs no catchment polygons.
#'
#' Writes a raster of subbasin indices (cell-centre rule, the cells
#' [fasttrib_points()] summarises) and returns, per unnested group, the
#' subbasin index -> outlet distance table, the outlet coordinates and the
#' group's bounding box.
#' @noRd
.outlet_plan <- function(db_fp, unnest_catchment, dist_to_outlet_path, temp_dir) {
  dist <- terra::rast(dist_to_outlet_path)
  targets <- unique(as.character(unnest_catchment$link_id))

  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  us_fp <- DBI::dbGetQuery(
    con,
    paste0(
      "SELECT pour_point_id, origin_link_id FROM us_flowpaths ",
      "WHERE pour_point_id IN (",
      paste0("'", targets, "'", collapse = ", "),
      ")"
    )
  )
  us_fp[] <- lapply(us_fp, as.character)

  sb_ids <- unique(us_fp$origin_link_id)
  sb <- .rasterize_subbasins(
    db_fp,
    sb_ids,
    dist,
    file.path(temp_dir, "subb_idx.tif")
  )
  subb_idx_path <- sb$path
  bb <- sb$bbox

  # Minimum distance per subbasin, then per target over its upstream subbasins
  zmin <- terra::zonal(dist, terra::rast(subb_idx_path), fun = "min", na.rm = TRUE)
  sb_min <- rep(NA_real_, length(sb_ids))
  sb_min[zmin[[1]]] <- zmin[[2]]

  us_fp$sb_idx <- match(us_fp$origin_link_id, sb_ids)
  us_fp <- us_fp[!is.na(us_fp$sb_idx), ]
  us_fp$sb_min <- sb_min[us_fp$sb_idx]
  outlet_dist <- suppressWarnings(
    tapply(us_fp$sb_min, us_fp$pour_point_id, min, na.rm = TRUE)
  )
  outlet_dist[!is.finite(outlet_dist)] <- NA_real_

  outlets <- sf::read_sf(
    db_fp,
    query = .build_sql_in("stream_links", "link_id", targets)
  )
  outlets$link_id <- as.character(outlets$link_id)
  outlet_coords <- sf::st_coordinates(outlets)[, 1:2, drop = FALSE]

  groups <- split(unnest_catchment$link_id, unnest_catchment$unn_group)
  groups <- lapply(groups, function(tg) {
    tg <- unique(tg)
    rows <- us_fp[us_fp$pour_point_id %in% tg & !is.na(bb[us_fp$sb_idx, 1]), ]
    if (nrow(rows) == 0L) {
      return(NULL)
    }
    if (anyDuplicated(rows$sb_idx) > 0L) {
      cli::cli_warn(
        "Overlapping catchments in an unnested group; the first target is used for shared subbasins."
      )
      rows <- rows[!duplicated(rows$sb_idx), ]
    }
    list(
      table = data.frame(
        sb_idx = rows$sb_idx,
        outlet_dist = as.numeric(outlet_dist[rows$pour_point_id])
      ),
      outlet_xy = outlet_coords[outlets$link_id %in% tg, , drop = FALSE],
      window = .window_of(bb, rows$sb_idx)
    )
  })
  groups <- groups[!vapply(groups, is.null, logical(1))]

  list(subb_idx_path = subb_idx_path, groups = groups)
}

#' Run futures with at most `n_workers` pending, handling each value in turn
#'
#' Unlike creating every future first and collecting them afterwards, results
#' are handed to `on_value()` (and can be written and deleted) while later
#' tasks still run, so their files never all exist at once.
#' @noRd
.run_rolling <- function(arg_list, fun, n_workers, on_value, packages) {
  n_workers <- max(1L, as.integer(n_workers))
  n <- length(arg_list)
  pending <- list()
  i <- 0L
  while (i < n || length(pending) > 0L) {
    while (i < n && length(pending) < n_workers) {
      i <- i + 1L
      args <- arg_list[[i]]
      pending[[length(pending) + 1L]] <- future::futureCall(
        fun,
        args = args,
        seed = NULL,
        globals = c("args"),
        packages = packages
      )
    }
    done <- vapply(pending, future::resolved, logical(1))
    if (!any(done)) {
      done[1] <- TRUE # wait for the oldest
    }
    for (f in pending[done]) {
      on_value(future::value(f))
    }
    pending <- pending[!done]
  }
  invisible(NULL)
}

#' Worker for calculating iFLO and HAiFLO weights of one unnested group
#'
#' Works on the group's bounding box only, and writes a raster of that size.
#' Definitions follow `hydroweight::hydroweight()`:
#' iFLO = inv(flow distance to the target's outlet);
#' HAiFLO = iFLO * (flow accumulation + 1), with the outlet cell set to NA.
#' Cells outside the targets' upstream subbasins are NA.
#' @noRd
.O_target_worker <- carrier::crate(
  function(
    unn_group,
    group,
    outlet_xy,
    window,
    temp_dir,
    dist_to_outlet_path,
    subb_idx_path,
    accum_path,
    inv_function,
    weighting_scheme,
    n_cores = 1L,
    progressor = NULL
  ) {
    inv_function <- inv_function[[1]]
    weighting_scheme <- weighting_scheme[[1]]

    # Setup -------------------------------------------------------------------
    temp_dir_sub <- file.path(temp_dir, basename(tempfile()))
    dir.create(temp_dir_sub)

    old_terra_opts <- ihydro:::.set_terra_options(
      n_cores = n_cores,
      temp_dir = temp_dir_sub,
      verbose = FALSE
    )
    # NOTE: on.exit runs FIFO, so tmpFiles must be registered BEFORE
    # .restore_terra_options to ensure it cleans temp_dir_sub (not the global dir).
    on.exit(
      suppressWarnings(
        terra::tmpFiles(
          current = TRUE,
          orphan = FALSE,
          old = FALSE,
          remove = TRUE
        )
      ),
      add = TRUE
    )
    on.exit(ihydro:::.restore_terra_options(old_terra_opts), add = TRUE)
    on.exit(
      suppressWarnings(unlink(temp_dir_sub, recursive = TRUE, force = TRUE)),
      add = TRUE
    )
    on.exit(gc(verbose = FALSE), add = TRUE)

    # Group window (one cell of margin) ---------------------------------------
    dist <- terra::rast(dist_to_outlet_path)
    win <- terra::align(terra::ext(window), dist, snap = "out")
    win <- terra::extend(win, terra::res(dist))
    win <- terra::intersect(win, terra::ext(dist))

    dist <- terra::crop(dist, win, snap = "out")
    subb_idx <- terra::crop(terra::rast(subb_idx_path), win, snap = "out")

    # Flow distance to each target's outlet -----------------------------------
    outlet_r <- terra::classify(
      subb_idx,
      cbind(group$sb_idx, group$outlet_dist),
      others = NA
    )
    iDW_rasts <- dist - outlet_r

    out_rasts <- list()

    # iFLO generation ---------------------------------------------------------
    iFLO_inv <- terra::app(iDW_rasts, fun = inv_function)
    if ("iFLO" %in% weighting_scheme) {
      names(iFLO_inv) <- paste0("iFLO_unn_group", unn_group)
      out_rasts[[names(iFLO_inv)]] <- iFLO_inv
    }

    # HAiFLO generation -------------------------------------------------------
    if ("HAiFLO" %in% weighting_scheme) {
      flow_accum <- terra::crop(terra::rast(accum_path), win, snap = "out")
      HAiFLO_inv <- iFLO_inv * (flow_accum + 1)
      outlet_cells <- terra::cellFromXY(HAiFLO_inv, outlet_xy)
      outlet_cells <- outlet_cells[!is.na(outlet_cells)]
      if (length(outlet_cells) > 0L) {
        HAiFLO_inv[outlet_cells] <- NA
      }
      names(HAiFLO_inv) <- paste0("HAiFLO_unn_group", unn_group)
      out_rasts[[names(HAiFLO_inv)]] <- HAiFLO_inv
    }

    out_rasts <- terra::rast(out_rasts)
    outfile <- file.path(temp_dir, paste0("OT_", unn_group, ".tif"))
    terra::writeRaster(
      out_rasts,
      filename = outfile,
      overwrite = TRUE,
      datatype = "FLT4S",
      gdal = c("COMPRESS=NONE")
    )

    if (!is.null(progressor)) {
      progressor()
    }

    return(outfile)
  }
)
