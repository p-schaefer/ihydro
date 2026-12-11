# Tests for assess_streams(): derived streams against mapped streams

test_that(".line_steps() cuts lines into steps no longer than max_length", {
  lines <- sf::st_sf(
    feature = c(1, 2),
    line_id = c(1, 2),
    geometry = sf::st_sfc(
      sf::st_linestring(rbind(c(0, 0), c(100, 0))),
      sf::st_linestring(rbind(c(0, 10), c(0, 40), c(30, 40))),
      crs = 32617
    )
  )
  steps <- ihydro:::.line_steps(lines, max_length = 10)
  expect_true(all(steps$length <= 10 + 1e-9))
  expect_equal(as.numeric(tapply(steps$length, steps$line_id, sum)), c(100, 60))
  # the steps of a line follow each other
  first <- steps[steps$line_id == 1, ]
  expect_equal(first$x1[-nrow(first)], first$x0[-1])
  expect_equal(first$xm, (first$x0 + first$x1) / 2)
})

test_that(".weighted_quantile() weights each value", {
  expect_equal(ihydro:::.weighted_quantile(c(1, 2, 3), c(1, 1, 1), 0.5), 2)
  expect_equal(ihydro:::.weighted_quantile(c(3, 1, 2), c(8, 1, 1), c(0.5, 0.9)), c(3, 3))
  expect_true(is.na(ihydro:::.weighted_quantile(numeric(0), numeric(0), 0.5)))
})

test_that("unmatched mapped streams are returned as stretches", {
  steps <- data.frame(
    feature = c(1, 1, 1, 1, 2, 2),
    line_id = c(1, 1, 1, 1, 2, 2),
    x0 = c(0, 10, 20, 30, 0, 10),
    y0 = c(0, 0, 0, 0, 50, 50),
    x1 = c(10, 20, 30, 40, 10, 20),
    y1 = c(0, 0, 0, 0, 50, 50),
    length = 10,
    matched = c(FALSE, FALSE, TRUE, FALSE, FALSE, TRUE)
  )
  stretches <- ihydro:::.unmatched_mapped(steps, sf::st_crs(32617))
  # two stretches on the first line (the last step of a line does not join
  # the first step of the next) and one on the second
  expect_equal(stretches$feature, c(1, 1, 2))
  expect_equal(stretches$length, c(20, 10, 10))
  expect_equal(as.numeric(sf::st_length(stretches)), c(20, 10, 10))

  steps$matched <- TRUE
  expect_equal(nrow(ihydro:::.unmatched_mapped(steps, sf::st_crs(32617))), 0)
})

test_that(".distance_to_lines() measures to the nearest line", {
  lines <- sf::st_sfc(
    sf::st_linestring(rbind(c(0, 0), c(100, 0))),
    sf::st_linestring(rbind(c(0, 50), c(100, 50))),
    crs = 32617
  )
  expect_equal(
    ihydro:::.distance_to_lines(rbind(c(50, 10), c(50, 45), c(110, 0)), lines),
    c(10, 5, 10)
  )
  expect_equal(ihydro:::.distance_to_lines(matrix(numeric(0), ncol = 2), lines), numeric(0))
})

# A network on a small part of the example DEM, built once
.assess_env <- new.env()
.assess_fixture <- function() {
  if (!is.null(.assess_env$fx)) {
    return(.assess_env$fx)
  }
  skip_on_cran()
  skip_if_not_installed("whitebox")
  dem <- ihydro::ex_data("elev_ned_30m.tif")
  dem <- terra::crop(dem, terra::ext(dem) * 0.35)
  streams <- ihydro::ex_data("streams.shp")
  build <- function(...) {
    ihydro::process_flowdir(dem = dem, output_filename = tempfile(fileext = ".gpkg"), ...)
  }
  .assess_env$fx <- list(
    streams = streams,
    unburned = build(threshold = 200L, depression_corr = "breach"),
    traced = build(burn_streams = streams, stream_heads = "burn_streams")
  )
  .assess_env$fx
}

test_that("assess_streams() compares the derived with the mapped streams", {
  fx <- .assess_fixture()
  assessed <- assess_streams(fx$traced, fx$streams)
  expect_s3_class(assessed, "ihydro_stream_assessment")
  expect_no_error(suppressMessages(print(assessed)))
  s <- assessed$summary
  expect_equal(nrow(s), 1)
  expect_equal(assessed$tolerance, 60)

  # streams traced from the heads of burned streams follow them closely
  expect_gt(s$mapped_matched, 0.9)
  expect_gt(s$stream_matched, 0.9)
  expect_lte(s$offset_median, s$offset_p90)
  expect_lte(s$offset_p90, assessed$tolerance)

  # the unmatched stretches are what the shares leave over
  expect_equal(
    sum(assessed$mapped_unmatched$length),
    s$mapped_length * (1 - s$mapped_matched),
    tolerance = 1e-6
  )
  expect_true(all(sf::st_geometry_type(assessed$stream_unmatched) == "LINESTRING"))

  # the virtual streams are the derived streams beyond two cells of the mapped
  # ones, which is the default tolerance here
  expect_equal(s$virtual_length, s$stream_length * (1 - s$stream_matched), tolerance = 1e-6)

  # the burn lowered the DEM
  expect_gt(s$dem_max_lowered, 1)
  expect_gt(s$dem_changed, 0)
})

test_that("a wider tolerance matches more, and the layer can be chosen", {
  fx <- .assess_fixture()
  narrow <- assess_streams(fx$unburned, fx$streams, tolerance = 30)$summary
  wide <- assess_streams(fx$unburned, fx$streams, tolerance = 120)$summary
  expect_lt(narrow$mapped_matched, wide$mapped_matched)
  expect_lt(narrow$stream_matched, wide$stream_matched)
  expect_equal(narrow$mapped_length, wide$mapped_length)
  expect_equal(narrow$virtual_length, 0)

  # without trimming, the two stream layers are the same
  expect_equal(
    assess_streams(fx$unburned, fx$streams, layer = "dem_streams_d8")$summary,
    assess_streams(fx$unburned, fx$streams)$summary
  )
  expect_error(assess_streams(fx$unburned, fx$streams, tolerance = 0), "tolerance")
  expect_error(assess_streams(list(), fx$streams), "ihydro")
})
