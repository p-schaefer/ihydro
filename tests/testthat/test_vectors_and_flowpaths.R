library(testthat)
skip_on_cran()

# Integration test: generate vectors and trace flowpaths works
test_that("generate_vectors and trace_flowpaths integration", {
  skip_if_not_installed("whitebox")

  dem <- ihydro::ex_data("elev_ned_30m.tif")
  streams <- ihydro::ex_data("streams.shp")
  points <- ihydro::ex_data("sites_nc.shp")

  out_gpkg <- file.path(tempdir(), "test_vectors.gpkg")
  if (file.exists(out_gpkg)) file.remove(out_gpkg)

  hydro_out <- ihydro::process_flowdir(
    dem = dem,
    threshold = 200L,
    burn_streams = streams,
    burn_depth = 5,
    depression_corr = "breach",
    return_products = TRUE,
    output_filename = out_gpkg,
    verbose = FALSE
  )

  # generate vectors
  gv <- ihydro::generate_vectors(
    input = hydro_out,
    points = points,
    site_id_col = "site_id",
    snap_distance = Inf,
    break_on_noSnap = FALSE,
    return_products = TRUE,
    temp_dir = NULL,
    verbose = FALSE
  )

  expect_s3_class(gv, "ihydro")
  layers <- ihydro::ihydro_layers(gv)
  expect_true("stream_lines" %in% layers$layer_name)
  expect_true("snapped_points" %in% layers$layer_name)

  # Stream lines run through the centres of the stream cells, like the other
  # layers, not half a cell beside them (wbt_raster_streams_to_vector() offset)
  lines <- ihydro::read_ihydro(gv, "stream_lines")
  strm <- ihydro::read_ihydro(gv, "dem_streams_d8_sub")
  xy <- unique(sf::st_coordinates(lines)[, 1:2])
  cell <- terra::cellFromXY(strm, xy)
  expect_equal(unname(terra::xyFromCell(strm, cell)), unname(xy))
  v <- terra::extract(strm, cell)[, 1]
  expect_true(all(!is.na(v) & v > 0))
  # so each link's outlet point lies on its line (single-cell links have none)
  outlets <- ihydro::read_ihydro(gv, "stream_links")
  outlets <- outlets[as.character(outlets$link_id) %in% as.character(lines$link_id), ]
  expect_gt(nrow(outlets), 0)
  on_line <- sf::st_is_within_distance(outlets, sf::st_union(lines), dist = 1e-6, sparse = FALSE)
  expect_true(all(on_line))

  # Links split at sampling points have their own lengths, not the whole
  # original link's (which generate_pdist() would count once per piece)
  attr <- ihydro::read_ihydro(gv, "stream_links_attr")
  line_len <- tapply(as.numeric(sf::st_length(lines)), as.character(lines$link_id), sum)
  line_len <- stats::setNames(as.numeric(line_len), names(line_len))
  pieces <- attr[grepl(".", attr$link_id, fixed = TRUE) |
    attr$link_id %in% sub("[.].*$", "", attr$link_id[grepl(".", attr$link_id, fixed = TRUE)]), ]
  expect_gt(nrow(pieces), 0)
  expect_equal(
    unname(pieces$link_lngth),
    unname(dplyr::coalesce(line_len[as.character(pieces$link_id)], 0)),
    tolerance = 1e-6
  )
  unsplit <- attr[!attr$link_id %in% pieces$link_id & attr$link_id %in% names(line_len), ]
  expect_equal(unname(unsplit$link_lngth), unname(line_len[as.character(unsplit$link_id)]), tolerance = 1e-6)

  # catchments are built from the flow paths
  expect_error(ihydro::get_catchment(gv, link_id = attr$link_id[1:2]), "trace_flowpaths")

  # trace flowpaths
  tf <- ihydro::trace_flowpaths(input = gv, pwise_dist = TRUE, pwise_all_links = FALSE, return_products = TRUE)
  expect_s3_class(tf, "ihydro")
  layers2 <- ihydro::ihydro_layers(tf)
  expect_true("us_flowpaths" %in% layers2$layer_name)
  expect_true("ds_flowpaths" %in% layers2$layer_name)

  # check that us_flowpaths has expected columns
  us <- tf$us_flowpaths
  expect_true(all(c("pour_point_id", "origin_link_id") %in% names(us)))

  # The vector layers are written to the GeoPackage as they are (not through
  # a shapefile, which renames the CRS and cuts field names to 10 characters):
  # one description of the CRS for rasters and vectors, one geometry type per
  # layer
  ihydro::get_catchment(tf, link_id = attr$link_id[1:2])
  raster_crs <- sf::st_crs(terra::rast(out_gpkg, "dem_d8"))$wkt
  con <- DBI::dbConnect(RSQLite::SQLite(), out_gpkg)
  stored <- DBI::dbGetQuery(
    con,
    "SELECT table_name, geometry_type_name FROM gpkg_geometry_columns"
  )
  DBI::dbDisconnect(con)
  geometry_type <- stats::setNames(stored$geometry_type_name, stored$table_name)
  expect_setequal(
    names(geometry_type),
    c(
      "DEM_Extent", "stream_links", "stream_lines", "stream_points",
      "Subbasins_poly", "snapped_points", "original_points", "Catchment_poly"
    )
  )
  for (layer in names(geometry_type)) {
    expect_identical(sf::st_crs(sf::read_sf(out_gpkg, layer = layer))$wkt, raster_crs, info = layer)
  }
  expect_identical(geometry_type[["Subbasins_poly"]], "MULTIPOLYGON")
  expect_identical(geometry_type[["Catchment_poly"]], "MULTIPOLYGON")
  expect_identical(geometry_type[["stream_lines"]], "LINESTRING")
  expect_identical(geometry_type[["stream_links"]], "POINT")
})
