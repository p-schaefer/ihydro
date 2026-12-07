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
