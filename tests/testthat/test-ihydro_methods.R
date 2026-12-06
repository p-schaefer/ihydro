# print(), summary() and plot() of ihydro objects

.methods_env <- new.env()

# A small network with sampling points, and the same DEM after
# process_flowdir() only
.methods_fixture <- function() {
  if (!is.null(.methods_env$fx)) {
    return(.methods_env$fx)
  }
  skip_on_cran()
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)
  dem <- ihydro::ex_data("elev_ned_30m.tif")
  dem <- terra::crop(dem, terra::ext(dem) * 0.35)
  flowdir_only <- ihydro::process_flowdir(
    dem = dem,
    threshold = 200L,
    depression_corr = "breach",
    output_filename = tempfile(fileext = ".gpkg")
  )
  network <- suppressWarnings(ihydro::process_hydrology(
    dem = dem,
    threshold = 200L,
    depression_corr = "breach",
    points = ihydro::ex_data("sites_nc.shp"),
    site_id_col = "site_id",
    snap_distance = 150,
    break_on_noSnap = FALSE,
    pwise_dist = TRUE,
    output_filename = tempfile(fileext = ".gpkg")
  ))
  .methods_env$fx <- list(flowdir_only = flowdir_only, network = network)
  .methods_env$fx
}

test_that("print() lists the layers by group", {
  fx <- .methods_fixture()
  out <- capture.output(printed <- print(fx$network))
  expect_identical(printed, fx$network)
  expect_match(out[1], "<ihydro>", fixed = TRUE)
  expect_match(out[1], basename(fx$network$outfile), fixed = TRUE)
  expect_true(any(grepl("^  hydro \\(\\d+\\):", out)))
  expect_true(any(grepl("flow_path \\(2\\):.*ds_flowpaths, us_flowpaths", out)))
  expect_true(any(grepl("sample_points", out)))
  # long groups are cut short
  expect_true(any(grepl("\\.\\.\\. \\(\\d+ more\\)", out)))

  # objects that also hold returned products say so
  with_products <- fx$network
  with_products$stream_lines <- 1
  expect_true(any(grepl(
    "Also held in this object: stream_lines",
    capture.output(print(with_products))
  )))
})

test_that("print() works for an object whose GeoPackage is gone", {
  gone <- structure(list(outfile = file.path(tempdir(), "no_such_file.gpkg")), class = "ihydro")
  out <- capture.output(print(gone))
  expect_match(out[1], "no_such_file.gpkg", fixed = TRUE)
  expect_match(out[2], "does not exist")
  expect_error(summary(gone), "not found")
})

test_that("summary() agrees with the tables of the GeoPackage", {
  fx <- .methods_fixture()
  s <- summary(fx$network)
  expect_s3_class(s, "summary.ihydro")

  links <- ihydro::read_ihydro(fx$network, "stream_links_attr")
  sites <- ihydro::read_ihydro(fx$network, "snapped_points")
  dem <- ihydro::read_ihydro(fx$network, "dem_final")

  expect_equal(s$network$links, nrow(links))
  expect_equal(s$network$outlets, sum(is.na(links$dslink_id1)))
  expect_equal(s$network$stream_length, sum(links$link_lngth))
  expect_equal(s$network$subbasin_area, sum(links$sbbsn_area))
  expect_equal(s$network$virtual_length, 0)
  expect_equal(s$network$stream_cells, nrow(ihydro::read_ihydro(fx$network, "stream_points_attr")))
  expect_identical(s$network$site_id_col, "site_id")
  expect_equal(s$network$sites, nrow(sites))
  expect_gt(s$network$sites, 0)

  expect_equal(c(s$dem$ncol, s$dem$nrow), c(terra::ncol(dem), terra::nrow(dem)))
  expect_equal(s$dem$resolution, terra::res(dem))
  expect_true(all(s$steps))
  expect_null(s$loi)
  expect_null(s$weights)
  expect_equal(s$file_size, file.size(fx$network$outfile))

  out <- capture.output(print(s))
  expect_true(any(grepl("Stream network", out)))
  expect_true(any(grepl("Sampling points.*\\(site_id\\)", out)))
  expect_false(any(grepl("virtual", out)))
})

test_that("summary() reports only the steps that were run", {
  fx <- .methods_fixture()
  s <- summary(fx$flowdir_only)
  expect_null(s$network)
  expect_equal(unname(s$steps), c(TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_false(is.null(s$dem))
  out <- capture.output(print(s))
  expect_false(any(grepl("Stream network", out)))
  expect_true(any(grepl("flow direction", out)))
})

test_that("summary() counts cached catchments", {
  fx <- .methods_fixture()
  links <- ihydro::read_ihydro(fx$network, "stream_links_attr")$link_id[1:3]
  invisible(ihydro::get_catchment(fx$network, link_id = links))
  expect_equal(summary(fx$network)$catchments, 3)
})

test_that("plot() draws every stage of the workflow", {
  fx <- .methods_fixture()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_identical(plot(fx$network), fx$network)
  expect_no_error(plot(fx$network, background = "dem_accum_d8"))
  expect_no_error(plot(fx$network, background = "none"))
  # before generate_vectors(): the stream cells
  expect_no_error(plot(fx$flowdir_only))
  expect_error(plot(fx$network, background = "hillshade"), "background")
  # arguments for the background raster: a title, colours, the scale's title
  expect_no_error(plot(
    fx$network,
    main = "A title",
    col = grDevices::terrain.colors(20),
    plg = list(title = "Elevation (m)")
  ))
  expect_no_error(plot(fx$network, background = "none", main = "A title"))
})
