testthat::test_that("process_flowdir runs and produces expected layers", {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("whitebox")
  testthat::skip_if_not_installed("terra")

  dem <- ihydro::ex_data("elev_ned_30m.tif")
  streams <- ihydro::ex_data("streams.shp")
  out_gpkg <- file.path(tempdir(), "test_hydro.gpkg")

  res <- ihydro::process_flowdir(
    dem = dem,
    burn_streams = streams,
    burn_depth = 5,
    depression_corr = "breach",
    threshold = 100L,
    return_products = FALSE,
    output_filename = out_gpkg,
    temp_dir = tempfile(),
    verbose = FALSE
  )

  expect_s3_class(res, "ihydro")
  layers <- ihydro::ihydro_layers(res)
  expect_true(any(grepl("dem_d8|dem_streams_d8|dem_accum_d8", layers$layer_name)))
})

# ── Options of process_flowdir() on a small part of the example DEM ──────────

.small_dem <- function() {
  dem <- ihydro::ex_data("elev_ned_30m.tif")
  terra::crop(dem, terra::ext(dem) * 0.35)
}

.small_flowdir <- function(...) {
  ihydro::process_flowdir(
    dem = .small_dem(),
    threshold = 200L,
    output_filename = tempfile(fileext = ".gpkg"),
    ...
  )
}

.dem_values <- function(x, layer = "dem_final") {
  terra::values(ihydro::read_ihydro(x, layer), mat = FALSE)
}

test_that("rasters are stored under their documented names", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  x <- .small_flowdir(depression_corr = "breach")
  layers <- ihydro::ihydro_layers(x)$layer_name
  expect_true(all(
    c("dem_raw", "dem_final", "dem_d8", "dem_accum_d8", "dem_accum_d8_sca", "dem_streams_d8", "dem_streams_d8_sub") %in% layers
  ))
  # the input DEM used to be stored as `Elevation`
  expect_false("Elevation" %in% layers)
  expect_equal(.dem_values(x, "dem_raw"), terra::values(.small_dem(), mat = FALSE), tolerance = 1e-6)
})

test_that("depression_corr = 'none' (or NULL) leaves the DEM as it is", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  none <- .small_flowdir(depression_corr = "none")
  expect_equal(.dem_values(none), .dem_values(none, "dem_raw"))
  # dem_raw and dem_final are two layers, although both come from the input
  expect_true(all(c("dem_raw", "dem_final") %in% ihydro::ihydro_layers(none)$layer_name))

  # NULL was documented as "no correction", but ran "fill"
  null <- .small_flowdir(depression_corr = NULL)
  expect_equal(.dem_values(null), .dem_values(none))

  fill <- .small_flowdir(depression_corr = "fill")
  expect_false(isTRUE(all.equal(.dem_values(fill), .dem_values(none))))
  # the default is "fill"
  expect_equal(.dem_values(.small_flowdir()), .dem_values(fill))

  expect_error(.small_flowdir(depression_corr = "smooth"), "depression_corr")
})

test_that("each burn option burns the streams on its own", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  streams <- ihydro::ex_data("streams.shp")
  unburned <- .dem_values(.small_flowdir(depression_corr = "none"))
  changed <- function(...) {
    burned <- .dem_values(.small_flowdir(depression_corr = "none", burn_streams = streams, ...))
    max(abs(burned - unburned), na.rm = TRUE)
  }

  expect_gt(changed(burn_depth = 5), 1)
  # burn_slope_depth without burn_depth used to burn nothing
  expect_gt(changed(burn_slope_dist = 250, burn_slope_depth = 5), 1)
  # a burn depth below 1 is not rounded down to no burn
  expect_gt(changed(burn_depth = 0.5), 0)

  expect_error(.small_flowdir(burn_streams = streams), "burn_depth")
})

test_that("process_hydrology() passes the burn options on unchanged", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)
  streams <- ihydro::ex_data("streams.shp")
  hydro <- function(...) {
    ihydro::process_hydrology(
      dem = .small_dem(),
      threshold = 200L,
      depression_corr = "breach",
      output_filename = tempfile(fileext = ".gpkg"),
      ...
    )
  }
  unburned <- .dem_values(.small_flowdir(depression_corr = "breach"))

  # burn_slope_depth without burn_depth used to fail ("argument is of length zero")
  sloped <- suppressWarnings(hydro(burn_streams = streams, burn_slope_dist = 250, burn_slope_depth = 5))
  expect_gt(max(abs(.dem_values(sloped) - unburned), na.rm = TRUE), 1)

  # burn_depth used to be truncated to an integer: 0.5 became no burn
  shallow <- suppressWarnings(hydro(burn_streams = streams, burn_depth = 0.5))
  expect_gt(max(abs(.dem_values(shallow) - unburned), na.rm = TRUE), 0)
})

test_that("stream_keep_thresh is validated", {
  expect_error(
    ihydro::process_flowdir(
      dem = .small_dem(),
      threshold = 200L,
      stream_keep_thresh = 0.5,
      output_filename = tempfile(fileext = ".gpkg")
    ),
    "burn_streams"
  )
  expect_error(
    ihydro::process_flowdir(
      dem = .small_dem(),
      threshold = 200L,
      burn_streams = ihydro::ex_data("streams.shp"),
      burn_depth = 5,
      stream_keep_thresh = 1.5,
      output_filename = tempfile(fileext = ".gpkg")
    ),
    "stream_keep_thresh"
  )
})

test_that(".burn_along_lines() lowers the cells along the lines by burn_depth", {
  dem <- terra::rast(nrows = 9, ncols = 9, xmin = 0, xmax = 270, ymin = 0, ymax = 270, crs = "EPSG:32617")
  terra::values(dem) <- 100
  # a line through the cell centres of the middle row
  line <- terra::vect(sf::st_sfc(sf::st_linestring(rbind(c(15, 135), c(255, 135))), crs = 32617))
  row <- terra::rowFromCell(dem, 1:81)
  lowered <- function(burn_depth) {
    burned <- ihydro:::.burn_along_lines(dem, line, burn_depth, width = sqrt(30))
    100 - terra::values(burned, mat = FALSE)
  }

  # it used to be rounded up to a multiple of 3: 6 for a depth of 5, 3 for 0.5
  for (depth in c(5, 6, 0.5)) {
    by <- lowered(depth)
    expect_equal(by[row == 5], rep(depth, 9))
    expect_equal(max(by), depth)
    # the cells beside the lines are lowered by a third or two thirds
    expect_true(all(abs(by[abs(row - 5) == 1] - depth / 3) < 1e-9))
    expect_true(all(by[abs(row - 5) > 1] == 0))
  }
})

test_that("burn_depth is applied as given", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  streams <- ihydro::ex_data("streams.shp")
  burned <- function(depth) {
    .dem_values(.small_flowdir(depression_corr = "none", burn_streams = streams, burn_depth = depth))
  }
  # depths of 4, 5 and 6 all burned 6, and gave the same DEM
  expect_false(isTRUE(all.equal(burned(5), burned(6))))
  # deeper burns lower the DEM more
  unburned <- .dem_values(.small_flowdir(depression_corr = "none"))
  drop <- function(depth) max(unburned - burned(depth), na.rm = TRUE)
  expect_lt(drop(0.5), drop(3))
  expect_lt(drop(3), drop(6))
})
