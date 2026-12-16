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
  # the slope of the trench burn, without its trench
  expect_gt(changed(burn_method = "trench", burn_slope_dist = 250, burn_slope_depth = 5), 1)
  # burn_streams alone: carved, as far as the DEM along the streams needs
  expect_gt(changed(), 1)
  # the sloped burn, with an estimated width and depth
  expect_gt(changed(burn_method = "slope"), 1)

  expect_error(.small_flowdir(burn_streams = streams, burn_method = "trench"), "burn_depth")
  expect_error(.small_flowdir(burn_streams = streams, burn_method = "slope", burn_depth = 5), "burn_slope_depth")
  expect_error(.small_flowdir(burn_streams = streams, burn_method = "dig"), "burn_method")
  expect_error(.small_flowdir(burn_streams = streams, burn_method = "carve", burn_slope_depth = 2), "no depth")
  expect_error(.small_flowdir(burn_streams = streams, burn_slope_shape = 0), "burn_slope_shape")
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

# ── The sloped burn ──────────────────────────────────────────────────────────

.settings <- function(x) {
  table <- ihydro::read_ihydro(x, "flowdir_settings")
  stats::setNames(table$value, table$setting)
}

test_that("burn_method is the method whose settings are given", {
  expect_equal(ihydro:::.match_burn_method(NULL, burn_depth = NULL), "carve")
  expect_equal(ihydro:::.match_burn_method(NULL, burn_depth = 5), "trench")
  expect_equal(ihydro:::.match_burn_method(NULL, burn_depth = 5, burn_slope_depth = 2), "trench")
  expect_equal(ihydro:::.match_burn_method(NULL, burn_depth = NULL, burn_slope_depth = 2), "slope")
  expect_equal(ihydro:::.match_burn_method(NULL, burn_depth = NULL, burn_slope_dist = 90), "slope")
  expect_equal(ihydro:::.match_burn_method("none", burn_depth = NULL), "none")
  expect_equal(ihydro:::.match_burn_method("slope", burn_depth = NULL), "slope")
  expect_equal(ihydro:::.match_burn_method("trench", burn_depth = NULL), "trench")
})

test_that(".slope_burn() falls from the depth at the streams to 0 at the distance", {
  distance <- terra::rast(nrows = 1, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 1, crs = "EPSG:32617")
  terra::values(distance) <- c(0, 25, 50, 75, 100, 150)
  lowered <- function(shape) {
    terra::values(ihydro:::.slope_burn(distance, dist = 100, depth = 8, shape = shape), mat = FALSE)
  }
  expect_equal(lowered(1), c(8, 6, 4, 2, 0, 0))
  expect_equal(lowered(2), c(8, 4.5, 2, 0.5, 0, 0))
  # a steeper slope at the stream, for the same depth and distance
  expect_true(all(lowered(3) <= lowered(2)))
})

test_that("the sloped burn lowers the DEM by the depth on the mapped streams", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  streams <- ihydro::ex_data("streams.shp")
  unburned <- .dem_values(.small_flowdir(depression_corr = "none"))
  burned <- .small_flowdir(
    depression_corr = "none",
    burn_streams = streams,
    burn_slope_dist = 150,
    burn_slope_depth = 4
  )
  lowered <- unburned - .dem_values(burned)
  expect_gte(min(lowered, na.rm = TRUE), -1e-5)
  # nothing is lowered beyond the distance, and there is no smoothing
  expect_true(any(lowered == 0, na.rm = TRUE))
  # the cells on the mapped streams are lowered by the full depth, and by
  # more where they are then carved; all others by less
  on_stream <- terra::rasterize(
    terra::project(streams, terra::crs(.small_dem())),
    .small_dem(),
    touches = TRUE
  )
  expect_equal(
    which(lowered > 4 - 1e-5),
    which(!is.na(terra::values(on_stream, mat = FALSE)) & !is.na(unburned))
  )
  expect_equal(min(lowered[lowered > 4 - 1e-5], na.rm = TRUE), 4, tolerance = 1e-4)

  settings <- .settings(burned)
  expect_equal(settings[["burn_method"]], "slope")
  expect_equal(as.numeric(settings[c("burn_slope_dist", "burn_slope_depth", "burn_slope_shape")]), c(150, 4, 2))
})

test_that("the width and depth of the sloped burn are estimated and recorded", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  burned <- .small_flowdir(burn_streams = ihydro::ex_data("streams.shp"), burn_method = "slope")
  settings <- .settings(burned)
  expect_equal(settings[["burn_method"]], "slope")
  # three cells wide
  expect_equal(as.numeric(settings[["burn_slope_dist"]]), 90)
  expect_gt(as.numeric(settings[["burn_slope_depth"]]), 0)
  # after a sloped burn, depressions are breached unless asked otherwise
  expect_equal(settings[["depression_corr"]], "breach")
  expect_equal(settings[["threshold"]], "200")
  carved <- .settings(.small_flowdir(burn_streams = ihydro::ex_data("streams.shp"), depression_corr = "fill"))
  expect_equal(carved[["depression_corr"]], "fill")
  # burn_streams alone is carved, which has no settings but records what it did
  expect_equal(carved[["burn_method"]], "carve")
  expect_false(any(c("burn_slope_dist", "burn_slope_depth") %in% names(carved)))
  share <- as.numeric(carved[["burn_carved_share"]])
  expect_true(share > 0 && share <= 1)
  expect_gte(as.numeric(carved[["burn_carved_max"]]), as.numeric(carved[["burn_carved_mean"]]))
  # without a burn the default is still to fill
  expect_equal(.settings(.small_flowdir())[c("burn_method", "depression_corr")], c(burn_method = "none", depression_corr = "fill"))
  expect_true("flowdir_settings" %in% ihydro::ihydro_layers(burned)$layer_name)
})

test_that(".estimate_burn_depth() makes the streams the lowest ground beside them", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  # ground that falls to the south, with a channel 2 lower in column 3; the
  # stream is mapped one column off the channel, in column 4
  dem <- terra::rast(nrows = 20, ncols = 7, xmin = 0, xmax = 70, ymin = 0, ymax = 200, crs = "EPSG:32617")
  cells <- seq_len(terra::ncell(dem))
  terra::values(dem) <- terra::yFromCell(dem, cells) - 2 * (terra::colFromCell(dem, cells) == 3)
  mapped <- sf::st_sf(geometry = sf::st_sfc(sf::st_linestring(rbind(c(35, 199), c(35, 1))), crs = 32617))
  temp_dir <- tempfile()
  dir.create(temp_dir)
  distance <- ihydro:::.distance_to_streams(dem, mapped, temp_dir)
  expect_equal(unique(terra::values(distance, mat = FALSE)[terra::colFromCell(dem, cells) == 4]), 0)
  expect_equal(terra::values(distance, mat = FALSE)[1:7], c(30, 20, 10, 0, 10, 20, 30))

  # every stream cell lies 2 above the channel beside it, whatever the fall
  # along the stream
  depth <- ihydro:::.estimate_burn_depth(dem, distance, dist = 30, shape = 2, temp_dir = temp_dir)
  expect_equal(unname(attr(depth, "rise")), rep(2, 4), tolerance = 1e-5)
  # the cell beside the stream keeps (1 - 10 / 30)^2 of the depth
  expect_equal(as.numeric(depth), 2 / (1 - (2 / 3)^2), tolerance = 1e-5)

  # with that burn, the mapped stream is no higher than the channel
  burned <- dem - ihydro:::.slope_burn(distance, 30, as.numeric(depth), 2)
  row <- terra::values(burned, mat = FALSE)[1:7]
  expect_equal(row[4], row[3], tolerance = 1e-5)
  expect_true(all(row[4] <= row[-4] + 1e-5))
})

# ── Carving ──────────────────────────────────────────────────────────────────

# ground that falls to the south by 1 per row (10 m cells), 7 columns wide
.falling_dem <- function(nrows = 20) {
  dem <- terra::rast(nrows = nrows, ncols = 7, xmin = 0, xmax = 70, ymin = 0, ymax = 10 * nrows, crs = "EPSG:32617")
  terra::values(dem) <- terra::yFromCell(dem, seq_len(terra::ncell(dem))) / 10
  dem
}
.line <- function(...) {
  sf::st_sf(geometry = sf::st_sfc(lapply(list(...), sf::st_linestring), crs = 32617))
}
.in_column <- function(x, col) {
  terra::values(x, mat = FALSE)[terra::colFromCell(x, seq_len(terra::ncell(x))) == col]
}

test_that(".carve_streams() cuts through a step along the stream, and nothing else", {
  dem <- .falling_dem()
  # an embankment 3 high across the valley, in rows 10 and 11
  on_bank <- terra::rowFromCell(dem, seq_len(terra::ncell(dem))) %in% 10:11
  dem[which(on_bank)] <- terra::values(dem, mat = FALSE)[on_bank] + 3
  # the line runs up the valley: its direction does not matter
  carved <- ihydro:::.carve_streams(dem, .line(rbind(c(35, 1), c(35, 199))))

  lowering <- carved$lowering
  expect_equal(unique(unlist(lapply(c(1:3, 5:7), function(col) .in_column(lowering, col)))), 0)
  along <- .in_column(dem - lowering, 4)
  # the stream falls all the way, and is lower than the ground beside it: in
  # its row and, diagonally, in the row below
  expect_true(all(diff(along) < 0))
  beside <- pmin(.in_column(dem, 3), .in_column(dem, 5))
  expect_true(all(along < beside))
  expect_true(all(along[-20] < beside[-1]))
  # The embankment is cut to below the stream above it (by 2) and the ground
  # below it (by 4). Elsewhere the stream is only put below the ground beside
  # it, which falls by 1 from row to row.
  cut <- .in_column(lowering, 4)
  expect_equal(max(cut), carved$max)
  expect_equal(cut[10:11], c(2, 4), tolerance = 0.01)
  expect_true(all(cut[-(10:11)] < 1.1))
})

test_that(".carve_streams() makes a stream beside the channel the lowest ground", {
  dem <- .falling_dem()
  # the channel of the DEM is 2 deep, in column 3; the stream is mapped in column 4
  in_channel <- terra::colFromCell(dem, seq_len(terra::ncell(dem))) == 3
  dem[which(in_channel)] <- terra::values(dem, mat = FALSE)[in_channel] - 2
  carved <- ihydro:::.carve_streams(dem, .line(rbind(c(35, 199), c(35, 1))))
  along <- .in_column(dem - carved$lowering, 4)
  expect_true(all(diff(along) < 0))
  expect_true(all(along < .in_column(dem, 3)))
  expect_true(all(along[-20] < .in_column(dem, 3)[-1]))
  # by the depth of the channel and its fall to the next row, not more
  cut <- .in_column(carved$lowering, 4)
  expect_true(all(cut[-20] > 2 & cut[-20] < 3.1))
  expect_equal(carved$share, 1)
})

test_that(".carve_streams() does not lead a stream out over the edge it starts at", {
  dem <- .falling_dem()
  # the stream comes in over the top edge, and its mapping ends mid-way: its
  # way out is its lower end, not the edge
  upper <- ihydro:::.carve_streams(dem, .line(rbind(c(35, 199), c(35, 95))))
  expect_lt(upper$max, 1.1)
  # two parts with a gap between them are each carved on their own
  parts <- ihydro:::.carve_streams(dem, .line(rbind(c(35, 199), c(35, 125)), rbind(c(35, 75), c(35, 1))))
  expect_lt(parts$max, 1.1)
  along <- .in_column(dem - parts$lowering, 4)
  expect_true(all(diff(along[1:7]) < 0))
  expect_true(all(diff(along[14:20]) < 0))
})

test_that("streams traced below carved mapped streams stay on them", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  streams <- ihydro::ex_data("streams.shp")
  traced <- ihydro::process_flowdir(
    dem = .small_dem(),
    burn_streams = streams,
    stream_heads = "burn_streams",
    output_filename = tempfile(fileext = ".gpkg")
  )
  matched <- ihydro::assess_streams(traced, streams)$summary
  unburned <- ihydro::process_flowdir(
    dem = .small_dem(),
    burn_streams = streams,
    burn_method = "none",
    stream_heads = "burn_streams",
    output_filename = tempfile(fileext = ".gpkg")
  )
  expect_equal(.settings(unburned)[["burn_method"]], "none")
  expect_equal(.dem_values(unburned), .dem_values(.small_flowdir()))
  expect_true("dem_streams_d8_virtual" %in% ihydro::ihydro_layers(unburned)$layer_name)
  expect_gt(matched$mapped_matched, 0.95)
  expect_gt(matched$stream_matched, 0.95)
  expect_gt(matched$stream_matched, ihydro::assess_streams(unburned, streams)$summary$stream_matched)
})

test_that("a depression correction that fails is an error", {
  temp_dir <- tempfile()
  dir.create(temp_dir)
  # no dem_final.tif to correct: WhiteboxTools writes nothing
  expect_error(
    suppressWarnings(suppressMessages(ihydro:::.correct_depressions("fill", temp_dir = temp_dir))),
    "could not be removed"
  )
})

test_that("least-cost breaching removes the depressions", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  breached <- .small_flowdir(depression_corr = "breach_least_cost", breach_dist = 20)
  expect_equal(.settings(breached)[["breach_dist"]], "20")
  expect_false(isTRUE(all.equal(.dem_values(breached), .dem_values(breached, "dem_raw"))))
  # every cell drains somewhere: only cells at the edge of the DEM have no
  # flow direction
  d8 <- ihydro::read_ihydro(breached, "dem_d8")
  no_flow <- which(terra::values(d8, mat = FALSE) == 0)
  row <- terra::rowFromCell(d8, no_flow)
  col <- terra::colFromCell(d8, no_flow)
  expect_true(all(row %in% c(1, terra::nrow(d8)) | col %in% c(1, terra::ncol(d8))))
  # breach_dist is only recorded for that method
  expect_false("breach_dist" %in% names(.settings(.small_flowdir(depression_corr = "breach"))))
})

test_that("a depression tool that stops before writing its output is run again", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  # FillDepressions can stop ("Error unwrapping 'output'") without writing
  # its output; here it does so twice, then runs. The real tool can stop as
  # well (often on macOS): it is run until it has written its output, so that
  # the calls counted are the two stops and the one run that works
  real_fill <- whitebox::wbt_fill_depressions
  working_fill <- function(dem, output, ...) {
    for (i in 1:10) {
      real_fill(dem = dem, output = output, ...)
      if (file.exists(file.path(whitebox::wbt_wd(), output))) break
    }
    invisible(NULL)
  }
  calls <- 0L
  local_mocked_bindings(
    wbt_fill_depressions = function(...) {
      calls <<- calls + 1L
      if (calls <= 2L) {
        message("WhiteboxTools stopped")
        return(invisible(NULL))
      }
      working_fill(...)
    },
    .package = "whitebox"
  )
  expect_no_message(filled <- .small_flowdir(depression_corr = "fill"), message = "stopped")
  expect_identical(calls, 3L)

  local_mocked_bindings(wbt_fill_depressions = real_fill, .package = "whitebox")
  expect_equal(.dem_values(filled), .dem_values(.small_flowdir(depression_corr = "fill")))
})

test_that("a depression tool that never writes its output gives an error", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  calls <- 0L
  local_mocked_bindings(
    wbt_fill_depressions = function(...) {
      calls <<- calls + 1L
      invisible(NULL)
    },
    .package = "whitebox"
  )
  expect_error(
    suppressMessages(.small_flowdir(depression_corr = "breach_least_cost", breach_dist = 20)),
    "could not be removed"
  )
  expect_identical(calls, 50L)
})

# ── Streams traced from their heads ──────────────────────────────────────────

test_that("streams can be traced from the heads of the mapped streams", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  streams <- ihydro::ex_data("streams.shp")
  traced <- ihydro::process_flowdir(
    dem = .small_dem(),
    burn_streams = streams,
    stream_heads = "burn_streams",
    output_filename = tempfile(fileext = ".gpkg")
  )
  layers <- ihydro::ihydro_layers(traced)$layer_name
  expect_true(all(c("dem_streams_d8", "dem_streams_d8_sub", "dem_streams_d8_virtual") %in% layers))
  settings <- .settings(traced)
  expect_false("threshold" %in% names(settings))
  expect_gt(as.numeric(settings[["stream_heads"]]), 0)
  expect_equal(settings[["virtual_dist"]], "60")

  d8 <- ihydro::read_ihydro(traced, "dem_d8")
  stream_rast <- ihydro::read_ihydro(traced, "dem_streams_d8_sub")
  cell <- ihydro:::.stream_cells(stream_rast)
  # a traced stream runs to the edge of the DEM: every stream cell drains to
  # a stream cell, or off the grid
  drains_to <- ihydro:::.d8_next_cell(cell, terra::extract(d8, cell)[, 1], terra::nrow(d8), terra::ncol(d8))
  expect_true(all(is.na(drains_to) | drains_to %in% cell))

  # the heads are the free ends of the mapped streams, and are stream cells
  checked <- check_streams(streams, dem = .small_dem())
  heads <- checked$ends[checked$ends$type == "free", ]
  head_cell <- unique(terra::cellFromXY(d8, sf::st_coordinates(heads)))
  head_cell <- head_cell[!is.na(terra::extract(d8, head_cell)[, 1])]
  expect_equal(length(head_cell), as.numeric(settings[["stream_heads"]]))
  expect_true(all(head_cell %in% cell))

  # virtual streams: the stream cells beyond virtual_dist of the mapped ones
  virtual <- ihydro:::.stream_cells(ihydro::read_ihydro(traced, "dem_streams_d8_virtual"))
  expect_true(all(virtual %in% cell))
  mapped <- ihydro:::.read_stream_lines(streams, grid = d8)
  away <- ihydro:::.distance_to_lines(terra::xyFromCell(d8, cell), mapped) > 60
  expect_setequal(virtual, cell[away])
})

test_that("streams can be traced from given points, without mapped streams", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- .small_dem()
  heads <- terra::xyFromCell(dem, terra::cellFromRowCol(dem, c(40, 80, 120), c(50, 90, 130)))
  heads <- sf::st_as_sf(as.data.frame(heads), coords = 1:2, crs = sf::st_crs(terra::crs(dem)))
  traced <- ihydro::process_flowdir(
    dem = dem,
    stream_heads = heads,
    depression_corr = "breach",
    output_filename = tempfile(fileext = ".gpkg")
  )
  stream_rast <- ihydro::read_ihydro(traced, "dem_streams_d8_sub")
  cell <- ihydro:::.stream_cells(stream_rast)
  expect_true(all(terra::cellFromXY(stream_rast, sf::st_coordinates(heads)) %in% cell))
  # no mapped streams: no virtual streams
  expect_false("dem_streams_d8_virtual" %in% ihydro::ihydro_layers(traced)$layer_name)
  expect_equal(.settings(traced)[["stream_heads"]], "3")

  # the network can be built from it
  hydro <- suppressWarnings(ihydro::generate_vectors(traced))
  expect_true("stream_links" %in% ihydro::ihydro_layers(hydro)$layer_name)
})

test_that("threshold or stream_heads is needed", {
  expect_error(
    ihydro::process_flowdir(dem = .small_dem(), output_filename = tempfile(fileext = ".gpkg")),
    "threshold"
  )
  expect_error(
    ihydro::process_flowdir(
      dem = .small_dem(),
      stream_heads = "burn_streams",
      output_filename = tempfile(fileext = ".gpkg")
    ),
    "burn_streams"
  )
  expect_error(
    ihydro::process_flowdir(
      dem = .small_dem(),
      stream_heads = ihydro::ex_data("streams.shp"),
      output_filename = tempfile(fileext = ".gpkg")
    ),
    "points"
  )
})

# ── Trimming to mapped streams ───────────────────────────────────────────────

test_that("stream_keep_thresh trims the streams with every burn method, without a warning", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  n_cells <- function(x, layer) length(ihydro:::.stream_cells(ihydro::read_ihydro(x, layer)))
  burns <- list(
    trench = list(burn_depth = 5),
    carve = list(burn_method = "carve"),
    slope = list(burn_method = "slope"),
    none = list(burn_method = "none")
  )
  for (burn in names(burns)) {
    expect_no_warning(
      trimmed <- do.call(
        .small_flowdir,
        c(
          list(
            burn_streams = ihydro::ex_data("streams.shp"),
            depression_corr = "breach",
            stream_keep_thresh = 0.5
          ),
          burns[[burn]]
        )
      )
    )
    expect_true("dem_streams_d8_virtual" %in% ihydro::ihydro_layers(trimmed)$layer_name, info = burn)
    # dem_streams_d8 has all the streams, dem_streams_d8_sub those kept
    expect_lt(n_cells(trimmed, "dem_streams_d8_sub"), n_cells(trimmed, "dem_streams_d8"))
    expect_gt(n_cells(trimmed, "dem_streams_d8_sub"), 0)
  }
})

test_that("the trimming arguments are named arguments, with the same defaults in both functions", {
  trimming <- c("stream_keep_thresh", "chunk_size", "stream_keep_burnbuff", "stream_keep_dembuff")
  defaults <- list(stream_keep_thresh = NULL, chunk_size = 250, stream_keep_burnbuff = 25, stream_keep_dembuff = 1)
  expect_equal(as.list(formals(ihydro::process_flowdir))[trimming], defaults)
  expect_equal(as.list(formals(ihydro::process_hydrology))[trimming], defaults)
})

test_that("stream_keep_thresh cannot be used with stream_heads", {
  expect_error(
    .small_flowdir(
      burn_streams = ihydro::ex_data("streams.shp"),
      stream_heads = "burn_streams",
      stream_keep_thresh = 0.5
    ),
    "stream_heads"
  )
})
