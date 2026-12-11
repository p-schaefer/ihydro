# A DEM masked to a study area has NA cells. terra writes the NA cells of a
# float raster as NaN, and for a raster that is read from a file (any large
# one) it writes no NoData value with them. WhiteboxTools then takes the NA
# cells for terrain: `dem_final` got infinite and hugely negative elevations,
# and flow directions and accumulation covered the whole rectangle.

# The example DEM masked to a circle. `untagged = TRUE` gives the path of a
# GeoTIFF with NaN in the masked cells and no NoData value, which is what
# terra hands on for a large masked DEM.
.masked_dem <- function(untagged = FALSE) {
  dem <- ihydro::ex_data("elev_ned_30m.tif")
  dem <- terra::crop(dem, terra::ext(dem) * 0.35)
  e <- terra::ext(dem)
  centre <- terra::vect(
    cbind(mean(e[1:2]), mean(e[3:4])),
    crs = terra::crs(dem)
  )
  radius <- min(e[2] - e[1], e[4] - e[3]) / 2.5
  dem <- terra::mask(dem, terra::buffer(centre, radius))
  if (!untagged) {
    return(dem)
  }
  tagged <- tempfile(fileext = ".tif")
  path <- tempfile(fileext = ".tif")
  terra::writeRaster(dem, tagged, datatype = "FLT4S")
  sf::gdal_utils("translate", tagged, path, options = c("-a_nodata", "none"))
  stopifnot(!grepl("NoData Value", sf::gdal_utils("info", path, quiet = TRUE)))
  path
}

.expect_mask_kept <- function(x, dem) {
  outside <- is.na(terra::values(dem, mat = FALSE))
  layer_values <- function(layer) {
    terra::values(ihydro::read_ihydro(x, layer), mat = FALSE)
  }
  raw <- layer_values("dem_raw")
  final <- layer_values("dem_final")

  expect_gt(sum(outside), 0)
  expect_equal(sum(is.na(raw) != outside), 0)
  # NA where the DEM is NA, and nowhere else
  for (layer in c("dem_final", "dem_d8", "dem_accum_d8", "dem_accum_d8_sca")) {
    expect_equal(sum(is.na(layer_values(layer)) != outside), 0, label = layer)
  }
  expect_true(all(is.finite(final[!outside])))
  expect_true(all(is.na(layer_values("dem_streams_d8")[outside])))
  expect_true(all(is.na(layer_values("dem_streams_d8_sub")[outside])))
  # no cell drains more cells than the DEM has
  expect_lte(max(layer_values("dem_accum_d8"), na.rm = TRUE), sum(!outside))
  invisible(list(raw = raw, final = final, outside = outside))
}

test_that("process_flowdir() keeps the NA cells of a masked DEM", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- .masked_dem()

  for (depression_corr in c("breach", "fill")) {
    x <- ihydro::process_flowdir(
      dem = .masked_dem(untagged = TRUE),
      threshold = 200L,
      depression_corr = depression_corr,
      output_filename = tempfile(fileext = ".gpkg"),
      verbose = FALSE
    )
    v <- .expect_mask_kept(x, dem)
    # conditioning does not dig the DEM far below its lowest cell
    expect_gt(
      min(v$final, na.rm = TRUE),
      min(v$raw, na.rm = TRUE) - 5,
      label = depression_corr
    )
  }
})

test_that("process_flowdir() keeps the NA cells of a masked DEM held in memory", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- .masked_dem()
  x <- ihydro::process_flowdir(
    dem = dem,
    threshold = 200L,
    depression_corr = "breach",
    output_filename = tempfile(fileext = ".gpkg"),
    verbose = FALSE
  )
  .expect_mask_kept(x, dem)
})

test_that("process_flowdir() keeps the NA cells of a masked DEM when burning streams", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- .masked_dem()

  x <- ihydro::process_flowdir(
    dem = .masked_dem(untagged = TRUE),
    threshold = 200L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 6,
    burn_slope_dist = 250,
    burn_slope_depth = 5,
    depression_corr = "breach",
    output_filename = tempfile(fileext = ".gpkg"),
    verbose = FALSE
  )
  v <- .expect_mask_kept(x, dem)
  # lowered by the two burns at most (and a margin for smoothing/breaching)
  expect_gt(min(v$final - v$raw, na.rm = TRUE), -(6 + 5 + 25))
})

test_that("the network of a masked DEM stays inside the mask", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- .masked_dem()

  x <- ihydro::process_hydrology(
    dem = .masked_dem(untagged = TRUE),
    threshold = 200L,
    depression_corr = "breach",
    output_filename = tempfile(fileext = ".gpkg"),
    verbose = FALSE
  )
  outside <- is.na(terra::values(dem, mat = FALSE))
  subb <- ihydro::read_ihydro(x, "Subbasins_poly")
  # subbasins cover the DEM's cells, not the masked rectangle around them
  expect_lte(
    as.numeric(sum(sf::st_area(subb))),
    sum(!outside) * prod(terra::res(dem)) * 1.001
  )
  w <- ihydro::prep_weights(
    x,
    output_filename = tempfile(fileext = ".gpkg"),
    weighting_scheme = c("iFLS", "HAiFLS"),
    verbose = FALSE
  )
  for (layer in c("iFLS", "HAiFLS")) {
    values <- terra::values(ihydro::read_ihydro(w, layer), mat = FALSE)
    expect_true(all(is.na(values[outside])), label = layer)
    # cells that do not drain to a stream have no weight (NA), as in any DEM
    inside <- values[!outside]
    expect_true(all(is.finite(inside[!is.na(inside)])), label = layer)
    expect_gt(mean(!is.na(inside)), 0.5, label = layer)
  }
})

test_that(".write_wbt_raster() writes NA as a NoData value WhiteboxTools reads", {
  skip_if_not_installed("whitebox")
  r <- terra::rast(nrows = 5, ncols = 5, vals = c(NA, 1:24))
  path <- tempfile(fileext = ".tif")
  ihydro:::.write_wbt_raster(r, path)
  info <- sf::gdal_utils("info", path, quiet = TRUE)
  expect_match(info, "NoData Value=-32768")
  expect_identical(
    is.na(terra::values(terra::rast(path), mat = FALSE)),
    c(TRUE, rep(FALSE, 24))
  )
})

# ── Cells with NoData all around them ────────────────────────────────────────
# A cell with elevation and no neighbour (a sliver at the edge of a masked
# DEM) is a pit that cannot be raised to a neighbour: the pit filling of
# wbt_breach_depressions() gave it `Inf`, and process_flowdir() stopped.

test_that(".restore_lone_cells() restores the cells without a neighbour, and no other", {
  temp_dir <- tempfile()
  dir.create(temp_dir)
  before <- terra::rast(nrows = 8, ncols = 8, xmin = 0, xmax = 80, ymin = 0, ymax = 80, crs = "EPSG:32617")
  terra::values(before) <- NA_real_
  before[1:3, ] <- rep(c(30, 20, 10), each = 8)
  before[6, 6] <- 5
  before[8, 1] <- 4
  ihydro:::.write_wbt_raster(before, file.path(temp_dir, "dem_final.tif"))

  # nothing to restore: the corrected DEM is used as it is
  ihydro:::.write_wbt_raster(before - 1, file.path(temp_dir, "corrected.tif"))
  expect_identical(ihydro:::.restore_lone_cells("corrected.tif", temp_dir), "corrected.tif")
  expect_false(file.exists(file.path(temp_dir, "dem_restored.tif")))

  # the two lone cells (one in a corner of the raster) get their elevation
  # back; an infinite cell that has neighbours is not touched
  after <- before - 1
  after[6, 6] <- Inf
  after[8, 1] <- Inf
  after[2, 4] <- Inf
  ihydro:::.write_wbt_raster(after, file.path(temp_dir, "corrected.tif"), datatype = "FLT8S")
  expect_identical(ihydro:::.restore_lone_cells("corrected.tif", temp_dir), "dem_restored.tif")
  restored <- terra::rast(file.path(temp_dir, "dem_restored.tif"))
  expect_identical(terra::datatype(restored), "FLT8S")
  expect_equal(restored[6, 6][1, 1], 5)
  expect_equal(restored[8, 1][1, 1], 4)
  expect_identical(restored[2, 4][1, 1], Inf)
  expected <- terra::values(after, mat = FALSE)
  changed <- terra::cellFromRowCol(after, c(6, 8), c(6, 1))
  expect_equal(terra::values(restored, mat = FALSE)[-changed], expected[-changed])

  # only an infinite cell with neighbours: nothing is restored
  after[6, 6] <- 4
  after[8, 1] <- 3
  ihydro:::.write_wbt_raster(after, file.path(temp_dir, "corrected.tif"))
  unlink(file.path(temp_dir, "dem_restored.tif"))
  expect_identical(ihydro:::.restore_lone_cells("corrected.tif", temp_dir), "corrected.tif")
})

test_that("process_flowdir() keeps a cell with NoData all around it when breaching", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- .masked_dem()
  # two cells in the masked corners of the raster, away from the study area
  lone <- dem
  cells <- terra::cellFromRowCol(lone, c(3, terra::nrow(lone) - 2), c(3, terra::ncol(lone) - 2))
  stopifnot(all(is.na(lone[cells][, 1])))
  elevation <- terra::global(dem, "min", na.rm = TRUE)[[1]] + c(1, 2)
  lone[cells] <- elevation

  for (depression_corr in c("breach", "fill", "breach_least_cost")) {
    x <- ihydro::process_flowdir(
      dem = lone,
      threshold = 200L,
      depression_corr = depression_corr,
      output_filename = tempfile(fileext = ".gpkg"),
      verbose = FALSE
    )
    v <- .expect_mask_kept(x, lone)
    expect_equal(v$final[cells], elevation, tolerance = 1e-6, label = depression_corr)
    expect_equal(v$raw[cells], elevation, tolerance = 1e-6, label = depression_corr)
  }
})

# ── The same results whether terra works in memory or on disk ────────────────
# terra keeps a small raster in memory and a large one in temporary files, and
# writes the two differently: an NA cell of a file-backed raster is written
# without a NoData value (NaN for a float raster, the lowest integer for an
# integer one), so it is data to whatever reads the file next. The example
# data are small, so `todisk = TRUE` is what makes terra treat them as it
# treats a full-size DEM.

# Every layer of an ihydro GeoPackage, in a form that can be compared:
# rasters as their cell values; vector layers as their attribute table with
# the size (area or length) and the mean coordinates of each feature; tables
# as they are.
.all_layers <- function(x) {
  layers <- ihydro::ihydro_layers(x)
  out <- lapply(seq_len(nrow(layers)), function(i) {
    layer <- layers$layer_name[i]
    value <- ihydro::read_ihydro(x, layer)
    if (inherits(value, "SpatRaster")) {
      return(terra::values(value, mat = FALSE))
    }
    if (inherits(value, "sf")) {
      geom <- sf::st_geometry(value)
      xy <- sf::st_coordinates(geom)
      feature <- xy[, ncol(xy)]
      if (all(sf::st_dimension(geom) == 0)) {
        feature <- seq_len(nrow(xy))
      }
      table <- as.data.frame(sf::st_drop_geometry(value))
      table$.area <- as.numeric(sf::st_area(geom))
      table$.length <- as.numeric(sf::st_length(geom))
      table$.x <- as.numeric(tapply(xy[, 1], feature, mean))
      table$.y <- as.numeric(tapply(xy[, 2], feature, mean))
      return(table)
    }
    as.data.frame(value)
  })
  stats::setNames(out, layers$layer_name)
}

# The groups of non-overlapping catchments that the outlet weights are stored
# in have random IDs. Number them in the order of `weight_targets`, so two
# runs can be compared.
.number_groups <- function(layers) {
  ids <- unique(layers$weight_targets$unn_group)
  for (i in seq_along(ids)) {
    names(layers) <- sub(
      paste0("_unn_group", ids[i], "$"),
      paste0("_group", i),
      names(layers)
    )
  }
  layers$weight_targets$unn_group <- match(layers$weight_targets$unn_group, ids)
  layers[order(names(layers))]
}

# The whole workflow on a masked DEM: the network with sampling points and
# pairwise distances, catchments, weights, landscape layers and attributes.
.nodata_pipeline <- function(todisk) {
  old <- terra::terraOptions(print = FALSE)$todisk
  terra::terraOptions(todisk = todisk)
  on.exit(terra::terraOptions(todisk = old), add = TRUE)

  dem <- ihydro::ex_data("elev_ned_30m.tif")
  e <- terra::ext(dem)
  centre <- terra::vect(
    cbind(mean(e[1:2]), mean(e[3:4])),
    crs = terra::crs(dem)
  )
  dem <- terra::mask(
    dem,
    terra::buffer(centre, min(e[2] - e[1], e[4] - e[3]) * 0.45)
  )

  # some of the example sites are outside the mask, and are not snapped
  hydro <- suppressWarnings(ihydro::process_hydrology(
    dem = dem,
    threshold = 200L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 5,
    burn_slope_dist = 250,
    burn_slope_depth = 5,
    stream_keep_thresh = 0.5,
    depression_corr = "breach",
    points = ihydro::ex_data("sites_nc.shp"),
    site_id_col = "site_id",
    snap_distance = 500,
    break_on_noSnap = FALSE,
    pwise_dist = TRUE,
    pwise_all_links = TRUE,
    output_filename = tempfile(fileext = ".gpkg"),
    verbose = FALSE
  ))
  sites <- ihydro::read_ihydro(hydro, "snapped_points")$site_id
  catchments <- ihydro::get_catchment(hydro, sample_points = sites)

  weights <- ihydro::prep_weights(
    hydro,
    output_filename = tempfile(fileext = ".gpkg"),
    sample_points = sites,
    weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO"),
    verbose = FALSE
  )

  landuse <- tempfile(fileext = ".tif")
  terra::writeRaster(ihydro::ex_data("landuse_r.tif"), landuse)
  geology <- tempfile(fileext = ".shp")
  terra::writeVector(ihydro::ex_data("geology.shp"), geology)
  loi <- ihydro::process_loi(
    dem = dem,
    num_inputs = list(slope = landuse),
    cat_inputs = list(landcover = landuse, geology = geology),
    variable_names = list(geology = "GEO_NAME"),
    output_filename = tempfile(fileext = ".gpkg"),
    verbose = FALSE
  )

  attrs <- ihydro::fasttrib_points(
    input = hydro,
    out_filename = tempfile(fileext = ".csv"),
    loi_file = loi,
    iDW_file = weights,
    sample_points = sites,
    weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
    loi_numeric_stats = c("mean", "sd", "median", "min", "max", "sum"),
    quantiles = c(0.1, 0.9),
    verbose = FALSE
  )

  list(
    n_sites = length(sites),
    outside = is.na(terra::values(dem, mat = FALSE)),
    hydro = local({
      layers <- .all_layers(hydro)
      # random group IDs, as in the weights
      layers$unnest_catchment$unn_group <- match(
        layers$unnest_catchment$unn_group,
        unique(layers$unnest_catchment$unn_group)
      )
      layers
    }),
    catchment_area = as.numeric(sf::st_area(catchments)),
    weights = .number_groups(.all_layers(weights)),
    loi = .all_layers(loi),
    attrs = as.data.frame(attrs)
  )
}

test_that("the whole workflow gives the same results when terra works on disk", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  in_memory <- .nodata_pipeline(todisk = FALSE)
  on_disk <- .nodata_pipeline(todisk = TRUE)

  # the workflow ran on something: sites, links, catchments and attributes
  expect_gt(in_memory$n_sites, 5)
  expect_gt(nrow(in_memory$hydro$stream_links), 20)
  expect_equal(nrow(in_memory$attrs), in_memory$n_sites)
  expect_gt(ncol(in_memory$attrs), 50)
  expect_true(all(c("fcon_pwise_dist", "funcon_pwise_dist") %in% names(in_memory$hydro)))
  expect_gt(length(in_memory$weights), 4)

  # The same layers, and the same values in each. On disk, elevations and
  # weights are computed in single precision, hence the tolerance; flow
  # directions, flow accumulation and streams must be the same cell for cell.
  for (part in c("hydro", "weights", "loi")) {
    expect_identical(names(on_disk[[part]]), names(in_memory[[part]]), label = part)
    for (layer in names(in_memory[[part]])) {
      expect_equal(
        on_disk[[part]][[layer]],
        in_memory[[part]][[layer]],
        tolerance = 1e-5,
        label = paste(part, layer)
      )
    }
  }
  for (layer in c("dem_d8", "dem_accum_d8", "dem_streams_d8", "dem_streams_d8_sub")) {
    expect_identical(on_disk$hydro[[layer]], in_memory$hydro[[layer]], label = layer)
  }
  expect_equal(on_disk$catchment_area, in_memory$catchment_area)
  expect_equal(on_disk$attrs, in_memory$attrs, tolerance = 1e-5)

  # and no raster has a value in a cell the DEM does not have
  for (run in list(in_memory, on_disk)) {
    for (part in c("hydro", "weights", "loi")) {
      for (layer in names(run[[part]])) {
        values <- run[[part]][[layer]]
        if (is.numeric(values) && length(values) == length(run$outside)) {
          expect_true(all(is.na(values[run$outside])), label = paste(part, layer))
        }
      }
    }
  }
})

# ── NoData regions inside the DEM ────────────────────────────────────────────
# A NoData region enclosed by cells with elevation (a lake without elevation)
# is an outlet in the middle of the DEM. process_flowdir() says so, and leaves
# the DEM as it is.

.small_dem <- function() {
  r <- terra::rast(nrows = 20, ncols = 30, xmin = 0, xmax = 300, ymin = 0, ymax = 200, crs = "EPSG:32617")
  terra::values(r) <- seq_len(600)
  r
}

test_that(".enclosed_nodata() finds the NoData regions that do not reach the edge", {
  dem <- .small_dem()
  expect_identical(nrow(ihydro:::.enclosed_nodata(dem)), 0L)

  # the mask of a study area, and a hole that is open to the edge of the raster
  masked <- dem
  masked[1:3, ] <- NA
  masked[, 28:30] <- NA
  masked[10:12, 1:4] <- NA
  expect_identical(nrow(ihydro:::.enclosed_nodata(masked)), 0L)
  # a cell joined to the mask by a corner is part of the outside
  corner <- masked
  corner[4, 27] <- NA
  expect_identical(nrow(ihydro:::.enclosed_nodata(corner)), 0L)

  holes <- masked
  holes[15, 8] <- NA
  holes[8:10, 10:13] <- NA
  found <- ihydro:::.enclosed_nodata(holes)
  # the largest first, with the centre of its cells
  expect_identical(found$cells, c(12L, 1L))
  expect_equal(found$x, c(110, 75))
  expect_equal(found$y, c(115, 55))
})

test_that("enclosed NoData regions give a warning of their own class, and none without them", {
  holes <- .small_dem()
  holes[8:10, 10:13] <- NA
  holes[15, 8] <- NA
  expect_warning(
    ihydro:::.warn_enclosed_nodata(ihydro:::.enclosed_nodata(holes), terra::res(holes)),
    "2 NoData regions enclosed .*13 cells.*12 cells around x = 110, y = 115",
    class = "ihydro_enclosed_nodata"
  )
  dem <- .small_dem()
  expect_no_warning(ihydro:::.warn_enclosed_nodata(ihydro:::.enclosed_nodata(dem), terra::res(dem)))
})

test_that("process_flowdir() warns of a NoData region inside the DEM, and keeps it", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  run <- function(dem) {
    ihydro::process_flowdir(
      dem = dem,
      threshold = 200L,
      depression_corr = "breach",
      output_filename = tempfile(fileext = ".gpkg"),
      verbose = FALSE
    )
  }
  settings <- function(x) {
    table <- ihydro::read_ihydro(x, "flowdir_settings")
    stats::setNames(table$value, table$setting)
  }

  # the mask around a study area is not reported
  dem <- .masked_dem()
  expect_no_warning(x <- run(dem), class = "ihydro_enclosed_nodata")
  expect_false(any(grepl("^nodata_enclosed", names(settings(x)))))

  # a lake without elevation in the middle of it is
  lake <- dem
  centre <- c(terra::nrow(lake) %/% 2, terra::ncol(lake) %/% 2)
  lake[centre[1] + 0:5, centre[2] + 0:7] <- NA
  expect_warning(x <- run(lake), "1 NoData region enclosed .*48 cells", class = "ihydro_enclosed_nodata")
  expect_identical(
    unname(settings(x)[c("nodata_enclosed_regions", "nodata_enclosed_cells")]),
    c("1", "48")
  )
  # the DEM is used as given: the lake is NoData in every layer
  .expect_mask_kept(x, lake)
})
