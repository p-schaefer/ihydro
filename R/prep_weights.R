#' Prepare inverse distance weights
#'
#' Computes the weighting layers used by [fasttrib_points()] for
#' distance-weighted landscape attributes: stream-targeted weights (iFLS,
#' HAiFLS), which fall with the flow distance to the nearest stream, and
#' outlet-targeted weights (iFLO, HAiFLO), which fall with the flow distance
#' to the outlet of a catchment. The weights are written to a new GeoPackage,
#' which can be reused for any set of layers of interest.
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
#' Stream-targeted weights are one raster each, for the whole DEM.
#' Outlet-targeted weights differ for every target, and are computed only for
#' the requested targets (`sample_points`, `link_id`), in parallel over the
#' workers of the current [future::plan()]. They are stored unnested: the
#' weights of targets whose catchments do not overlap share one raster, one
#' per group of the `unnest_catchment` table (see [trace_flowpaths()]), named
#' `iFLO_unn_group<id>` and `HAiFLO_unn_group<id>`. The groups are made for
#' all links of the network, not only for the targets, so targets whose
#' catchments do not overlap can still be in different groups. The catchments
#' of a group that were not requested are `NA` in its raster. The targets are
#' listed in the table `weight_targets`, and [fasttrib_points()] refuses an
#' `iDW_file` that lacks the weights of its targets.
#'
#' Weights belong to the network they were made from. The file stores which one
#' that is, and [fasttrib_points()] refuses the weights for a network with other
#' flow directions or streams. It also refuses the outlet-targeted weights of a
#' sampling point that was moved after they were made. The stream-targeted
#' weights do not depend on the sampling points, and can still be used after
#' points were added or moved. Weight files made by ihydro 0.2.2 and earlier do
#' not store their network, and are used without this check.
#'
#' Weight files made by ihydro 0.0.3 and earlier used a different (and for
#' many catchments wrong) iFLO/HAiFLO definition and should be rebuilt.
#'
#' @param input An `ihydro` object from [trace_flowpaths()] or
#'   [process_hydrology()].
#' @param output_filename Character. Path of the GeoPackage to write the
#'   weights to. It must end in `.gpkg` and not exist yet.
#' @param sample_points Character vector of site IDs (values of the
#'   `site_id_col` column given to [generate_vectors()]), or `NULL` (default).
#' @param link_id Character vector of link IDs, or `NULL` (default). With both
#'   `sample_points` and `link_id` `NULL`, the outlet-targeted weights of all links are computed; with both
#'   given, the links of either.
#' @param weighting_scheme Character vector. The weights to compute: any of
#'   `"iFLS"`, `"HAiFLS"`, `"iFLO"` and `"HAiFLO"`. Default: all of them.
#' @param inv_function Function of the flow distance (in meters) that gives
#'   the weight. Default `function(x) (x * 0.001 + 1)^-1`. Its code is stored in
#'   the weight file, but not the values of variables it takes from outside.
#' @param return_products Logical. If `TRUE`, the weight rasters are also
#'   returned in the result, one element per scheme: a single-layer
#'   `SpatRaster` for iFLS and HAiFLS, and for iFLO and HAiFLO a `SpatRaster`
#'   with one layer per unnested group. Default `FALSE`.
#' @param mem_fraction Not used (terra manages the memory of the per-group
#'   computations); kept for compatibility.
#' @param temp_dir Character, or `NULL` (default) for a new temporary
#'   directory. Directory for intermediate files. It is removed at the end
#'   only if this call created it.
#' @param verbose Logical. If `TRUE`, progress messages are printed. Default
#'   `FALSE`.
#'
#' @return An `ihydro` object for the weight file. The GeoPackage holds the
#'   weight rasters, the polygon `DEM_Extent`, and the tables
#' - `weight_targets`: the targets with outlet-targeted weights (`link_id`),
#'   their group (`unn_group`), and the stream cell they end at (`ID`, as in
#'   `stream_points`);
#' - `weight_meta`: the code of `inv_function`, and the `network_fingerprint` of
#'   the network the weights were made from;
#' - `ihydro_versions`: see [ihydro_layers()].
#'
#' @seealso [fasttrib_points()], which uses the weights (and computes them in
#'   a temporary file when it is given none), and
#'   `vignette("landscape-attributes")`.
#'
#' @examples
#' \dontrun{
#' # A stream network with sampling points, from the example data
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250,
#'   break_on_noSnap = FALSE
#' )
#'
#' # Four sampling points whose catchments do not overlap
#' site_ids <- c("18", "47", "53", "80")
#' weights <- prep_weights(
#'   input = hydro,
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   sample_points = site_ids,
#'   weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO")
#' )
#'
#' ihydro_layers(weights)
#'
#' # The stream-targeted weights of the whole DEM
#' terra::plot(read_ihydro(weights, "iFLS"))
#'
#' # The outlet-targeted weights of a target are in the raster of its group.
#' # The four targets are in the same group, so one raster holds all four
#' # catchments, each weighted by the flow distance to its own outlet
#' targets <- read_ihydro(weights, "weight_targets")
#' targets
#' iFLO <- read_ihydro(weights, paste0("iFLO_unn_group", targets$unn_group[1]))
#' terra::plot(iFLO)
#' sites <- read_ihydro(hydro, "snapped_points")
#' plot(
#'   sf::st_geometry(sites[sites$site_id %in% site_ids, ]),
#'   pch = 21, bg = "white", add = TRUE
#' )
#' }
#'
#' @export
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
  .check_gpkg_path(output_filename, new = TRUE)

  weighting_scheme <- match.arg(weighting_scheme, several.ok = TRUE)
  stream_targeted <- any(grepl("iFLS", weighting_scheme)) # iFLS, HAiFLS
  outlet_targeted <- any(grepl("iFLO", weighting_scheme)) # iFLO, HAiFLO

  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)
  .local_tool_options()

  target_ids <- .resolve_targets(
    db_fp = input$outfile,
    sample_points = sample_points,
    link_id = link_id
  )

  # ── The rasters the weights are computed from ───────────────────────────
  .say(verbose, "Gathering necessary layers")
  temp_file <- function(name) file.path(temp_dir, name)

  accum <- read_ihydro(input, "dem_accum_d8")
  # hydroweight counts the cell itself: flow accumulation + 1
  flow_accum <- terra::app(accum, fun = function(x) x + 1)
  .write_wbt_raster(
    accum,
    temp_file("dem_accum_d8.tif")
  )

  dem <- read_ihydro(input, "dem_final")
  dem_crs <- terra::crs(dem)
  if (outlet_targeted) {
    .rasterize_network_outlets(input, dem, temp_dir)
  }
  .write_wbt_raster(
    dem,
    temp_file("dem_final.tif")
  )

  # ── Write the weights ───────────────────────────────────────────────────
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

  if (stream_targeted) {
    .say(verbose, "Preparing stream-targeted inverse distance weights")
    .write_stream_weights(
      input,
      flow_accum = flow_accum,
      inv_function = inv_function,
      weighting_scheme = weighting_scheme,
      dem_crs = dem_crs,
      temp_dir = temp_dir,
      output_filename = output_filename
    )
  }

  if (outlet_targeted) {
    .say(verbose, "Preparing outlet-targeted inverse distance weights")
    .write_outlet_weights(
      input,
      target_ids = target_ids,
      flow_accum = flow_accum,
      inv_function = inv_function,
      weighting_scheme = weighting_scheme,
      dem_crs = dem_crs,
      temp_dir = temp_dir,
      output_filename = output_filename,
      verbose = verbose
    )
  }

  sf::write_sf(
    data.frame(
      inv_function = .function_code(substitute(inv_function), inv_function),
      network_fingerprint = .network_fingerprint(input, temp_dir)
    ),
    output_filename,
    layer = "weight_meta",
    append = TRUE,
    delete_layer = FALSE,
    delete_dsn = FALSE
  )
  .record_versions(output_filename, "prep_weights", whitebox = TRUE)

  # ── Return ──────────────────────────────────────────────────────────────
  output <- list(outfile = output_filename)

  if (return_products) {
    weights <- as_ihydro(output_filename)
    weight_layers <- ihydro_layers(weights)$layer_name
    rast_list <- lapply(
      stats::setNames(weighting_scheme, weighting_scheme),
      function(scheme) {
        if (scheme %in% weight_layers) {
          return(read_ihydro(weights, scheme))
        }
        # iFLO / HAiFLO are stored as one layer per unnested group
        group_layers <- grep(
          paste0("^", scheme, "_unn_group"),
          weight_layers,
          value = TRUE
        )
        if (length(group_layers) == 0L) {
          return(NULL)
        }
        terra::rast(lapply(group_layers, function(l) read_ihydro(weights, l)))
      }
    )
    output <- c(output, rast_list[!vapply(rast_list, is.null, logical(1))])
  }

  structure(output, class = "ihydro")
}


#' Rasterise the outlets of the network, as `target_O.tif`
#'
#' The outlets are the links without a downstream link that end within two
#' cells of the edge of the DEM. The outlet-targeted weights are measured
#' along the flow paths to them.
#' @noRd
.rasterize_network_outlets <- function(input, dem, temp_dir) {
  outlets <- dplyr::left_join(
    read_ihydro(input, "stream_links"),
    read_ihydro(input, "stream_links_attr"),
    by = "link_id"
  )
  outlets <- dplyr::filter(outlets, is.na(dstrib_id1))

  dem_edge <- terra::clamp(dem, 1, 1) |>
    terra::as.polygons() |>
    terra::as.lines() |>
    terra::buffer(width = terra::res(dem)[[1]] * 2) |>
    sf::st_as_sf()
  outlets <- sf::st_filter(outlets, dem_edge)

  outlets <- outlets[, "link_id", drop = FALSE]
  outlets$link_id <- 1L
  sf::write_sf(outlets, file.path(temp_dir, "target_O.shp"))

  whitebox::wbt_vector_points_to_raster(
    input = file.path(temp_dir, "target_O.shp"),
    output = file.path(temp_dir, "target_O.tif"),
    base = file.path(temp_dir, "dem_accum_d8.tif"),
    field = "link_id",
    verbose_mode = FALSE,
    compress_rasters = FALSE
  )
  invisible(NULL)
}

#' Compute and write the stream-targeted weights (iFLS, HAiFLS)
#'
#' iFLS = inv(flow distance to the nearest stream); HAiFLS = iFLS * (flow
#' accumulation + 1), with the stream cells set to `NA`.
#' @noRd
.write_stream_weights <- function(
  input,
  flow_accum,
  inv_function,
  weighting_scheme,
  dem_crs,
  temp_dir,
  output_filename
) {
  streams <- .write_wbt_raster(
    read_ihydro(input, "dem_streams_d8_sub"),
    file.path(temp_dir, "dem_streams_d8_sub.tif"),
    gdal = c("COMPRESS=NONE")
  )
  whitebox::wbt_downslope_distance_to_stream(
    dem = file.path(temp_dir, "dem_final.tif"),
    streams = file.path(temp_dir, "dem_streams_d8_sub.tif"),
    output = file.path(temp_dir, "wbt_dist_to_stream.tif"),
    verbose_mode = FALSE
  )

  iFLS <- terra::app(
    terra::rast(file.path(temp_dir, "wbt_dist_to_stream.tif")),
    fun = inv_function
  )
  terra::crs(iFLS) <- dem_crs
  names(iFLS) <- "iFLS"
  if ("iFLS" %in% weighting_scheme) {
    .write_raster_gpkg(iFLS, output_filename)
  }

  if ("HAiFLS" %in% weighting_scheme) {
    HAiFLS <- iFLS * flow_accum
    HAiFLS <- terra::mask(HAiFLS, streams, maskvalues = 1)
    names(HAiFLS) <- "HAiFLS"
    .write_raster_gpkg(HAiFLS, output_filename)
  }
  invisible(NULL)
}

#' Compute and write the outlet-targeted weights (iFLO, HAiFLO)
#'
#' One layer per unnested group of targets (catchments that do not overlap),
#' named `<scheme>_unn_group<group>`, and the table `weight_targets`.
#' @noRd
.write_outlet_weights <- function(
  input,
  target_ids,
  flow_accum,
  inv_function,
  weighting_scheme,
  dem_crs,
  temp_dir,
  output_filename,
  verbose
) {
  n_cores <- .n_workers()
  dist_to_outlet_path <- file.path(temp_dir, "wbt_dist_to_outlet.tif")

  whitebox::wbt_downslope_distance_to_stream(
    dem = file.path(temp_dir, "dem_final.tif"),
    streams = file.path(temp_dir, "target_O.tif"),
    output = dist_to_outlet_path,
    verbose_mode = FALSE
  )

  # Only the requested targets: the other catchments of their groups are not
  # computed (their cells stay NA in the group layers). The targets are
  # listed in `weight_targets`, which fasttrib_points() checks.
  unnest_catchment <- read_ihydro(input, "unnest_catchment")
  unnest_catchment$link_id <- as.character(unnest_catchment$link_id)
  unnest_catchment <- unnest_catchment[
    unnest_catchment$link_id %in% as.character(target_ids$link_id),
  ]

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
      ext_r <- terra::extend(rast_in[[ii]], dem_ext)
      .write_raster_gpkg(ext_r, output_filename)
      # extend() writes a full-extent temporary file when the result does not
      # fit in memory, and terra keeps it until the session ends: remove it now
      tmp <- terra::sources(ext_r)
      tmp <- tmp[nzchar(tmp) & grepl("^spat_", basename(tmp))]
      rm(ext_r)
      gc(verbose = FALSE) # on Windows the file stays open until the object is freed
      if (length(tmp)) unlink(tmp)
    }
    rm(rast_in)
    gc(verbose = FALSE)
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
      fun = .outlet_weights_worker,
      n_workers = n_cores,
      on_value = write_group,
      packages = c("terra", "ihydro")
    )
  })

  links <- read_ihydro(input, "stream_links_attr")
  sf::write_sf(
    data.frame(
      link_id = unnest_catchment$link_id,
      unn_group = as.character(unnest_catchment$unn_group),
      # the stream cell the weights are measured to
      ID = links$ID[match(unnest_catchment$link_id, links$link_id)]
    ),
    output_filename,
    layer = "weight_targets",
    append = FALSE,
    delete_layer = TRUE,
    delete_dsn = FALSE
  )
  invisible(NULL)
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
.outlet_weights_worker <- carrier::crate(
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
    # A crate sees only base R and its arguments: reach ihydro's internal
    # helpers through its namespace (the worker loads ihydro)
    ns <- asNamespace("ihydro")
    temp_dir_sub <- file.path(temp_dir, basename(tempfile()))
    dir.create(temp_dir_sub)

    old_terra_opts <- ns$.set_terra_options(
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
    on.exit(ns$.restore_terra_options(old_terra_opts), add = TRUE)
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
