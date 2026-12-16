# How the layers of a GeoPackage were made (R/metadata.R): the settings and the
# versions of each step, and which network a weight file was made from.

# ── Without WhiteboxTools ────────────────────────────────────────────────────

# A grid of 4 x 5 cells that drains to the east, with streams in its third row
.flow_grid <- function(values) {
  terra::rast(nrows = 4, ncols = 5, xmin = 0, xmax = 150, ymin = 0, ymax = 120, crs = "EPSG:32617", vals = values)
}
.east <- c(NA, rep(2, 18), 0)
.third_row <- c(rep(NA, 10), rep(1, 5), rep(NA, 5))

# A GeoPackage with those rasters and the link attributes that are looked up
.flow_gpkg <- function(d8 = .east, streams = .third_row, links = data.frame(link_id = c("1", "2"), ID = c(3, 5))) {
  fp <- tempfile(fileext = ".gpkg")
  ihydro:::.write_raster_gpkg(.flow_grid(d8), fp, layer_name = "dem_d8")
  ihydro:::.write_raster_gpkg(.flow_grid(streams), fp, layer_name = "dem_streams_d8_sub")
  ihydro:::.write_table(fp, links, "stream_links_attr")
  ihydro::as.ihydro(fp)
}

# A weight file for targets in one unnested group ("a"), as prep_weights()
# writes it; `fingerprint = NULL` and `outlet = NULL` as ihydro 0.2.2 wrote it
.weight_gpkg <- function(fingerprint = NULL, link_id = c("1", "2"), outlet = NULL) {
  fp <- tempfile(fileext = ".gpkg")
  for (layer in c("iFLS", "iFLO_unn_groupa")) {
    ihydro:::.write_raster_gpkg(.flow_grid(1), fp, layer_name = layer)
  }
  meta <- data.frame(inv_function = "function(x) x")
  meta$network_fingerprint <- fingerprint
  targets <- data.frame(link_id = link_id, unn_group = "a")
  targets$ID <- outlet
  sf::write_sf(meta, fp, layer = "weight_meta", append = TRUE)
  sf::write_sf(targets, fp, layer = "weight_targets", append = TRUE)
  ihydro::as.ihydro(fp)
}

test_that(".flow_fingerprint() changes with every flow direction and stream cell", {
  fingerprint <- function(d8 = .east, streams = .third_row) {
    ihydro:::.flow_fingerprint(.flow_grid(d8), .flow_grid(streams))
  }
  same <- fingerprint()
  expect_match(same, "^[a-p]{12}$") # letters only: never read back as a number
  expect_identical(fingerprint(), same)

  expect_false(fingerprint(d8 = replace(.east, 8, 4)) == same) # another direction
  expect_false(fingerprint(d8 = replace(.east, 8, 0)) == same) # no flow
  expect_false(fingerprint(d8 = replace(.east, 20, NA)) == same) # no data is not "no flow"
  expect_false(fingerprint(streams = replace(.third_row, 10, 1)) == same) # a stream cell more
  expect_false(fingerprint(streams = replace(.third_row, 11, NA)) == same) # and one less
})

test_that(".flow_fingerprint() does not depend on how the rasters are stored or read", {
  d8 <- .flow_grid(.east)
  streams <- .flow_grid(.third_row)
  same <- ihydro:::.flow_fingerprint(d8, streams)
  # one row at a time, two rows at a time
  expect_identical(ihydro:::.flow_fingerprint(d8, streams, block_cells = 1), same)
  expect_identical(ihydro:::.flow_fingerprint(d8, streams, block_cells = 10), same)
  # the background of the streams is 0 or no data, and streams can be numbered
  background <- replace(.third_row * 7, is.na(.third_row), 0)
  expect_identical(ihydro:::.flow_fingerprint(d8, .flow_grid(background)), same)
  # in the GeoPackage
  expect_identical(ihydro:::.network_fingerprint(.flow_gpkg()), same)
})

test_that(".flow_fingerprint() is stable across versions and platforms", {
  # With a change here, the weight files made before are refused: change it
  # only on purpose.
  expect_identical(ihydro:::.flow_fingerprint(.flow_grid(.east), .flow_grid(.third_row)), "dgdhmlllogne")
})

test_that(".network_fingerprint() takes the stored one when there is one", {
  network <- .flow_gpkg()
  ihydro:::.write_table(
    network$outfile,
    ihydro:::.settings_table(list(threshold = 100L, network_fingerprint = "abcdefghijkl")),
    "flowdir_settings"
  )
  expect_identical(ihydro:::.network_fingerprint(network), "abcdefghijkl")

  # settings of ihydro 0.2.2, without it: computed from the rasters
  ihydro:::.write_table(network$outfile, ihydro:::.settings_table(list(threshold = 100L)), "flowdir_settings")
  expect_identical(
    ihydro:::.network_fingerprint(network),
    ihydro:::.flow_fingerprint(.flow_grid(.east), .flow_grid(.third_row))
  )
})

test_that("weights of another network are refused", {
  network <- .flow_gpkg()
  other <- .flow_gpkg(streams = replace(.third_row, 10, 1))
  weights <- .weight_gpkg(ihydro:::.network_fingerprint(network))

  expect_no_error(ihydro:::.check_weight_network(weights, network))
  expect_no_error(ihydro:::.check_weight_network(weights, .flow_gpkg())) # the same network, rebuilt
  expect_error(ihydro:::.check_weight_network(weights, other), "another network")

  # weight files of earlier versions do not say which network they are from
  expect_no_error(ihydro:::.check_weight_network(.weight_gpkg(), other))
})

test_that("outlet weights are refused for a target whose outlet is elsewhere now", {
  network <- .flow_gpkg() # link 1 ends at stream cell 3, link 2 at 5
  targets <- data.frame(link_id = c("2", "1"), unn_group = "a")
  check <- function(weights, scheme) ihydro:::.check_weight_file(weights, scheme, targets, network)

  expect_no_error(check(.weight_gpkg(outlet = c(3, 5)), "iFLO"))
  expect_error(check(.weight_gpkg(outlet = c(3, 4)), "iFLO"), "not where they were")
  expect_error(check(.weight_gpkg(outlet = c(3, 4)), "iFLO"), "link_id \"2\"")
  # iFLS is measured to the streams, whatever the outlets
  expect_no_error(check(.weight_gpkg(outlet = c(3, 4)), "iFLS"))
  # weight files of earlier versions do not have the outlets
  expect_no_error(check(.weight_gpkg(), "iFLO"))
  # a target without weights is still reported as such
  expect_error(check(.weight_gpkg(link_id = "1", outlet = 3), "iFLO"), "no iFLO/HAiFLO weights")
})

test_that(".function_code() keeps the code of a function, however it is given", {
  code <- function(fun = function(x) (x * 0.001 + 1)^-1) ihydro:::.function_code(substitute(fun), fun)
  distance <- c(0, 10, 2500)
  weights_of <- function(text) eval(parse(text = text))(distance)

  # written in the call, or the default: as it was written
  expect_identical(code(), "function(x) (x * 0.001 + 1)^-1")
  expect_identical(code(function(x) exp(-x / 500)), "function(x) exp(-x/500)")

  # by name: the code too, not the name only
  my_decay <- function(x) {
    half <- x / 2
    exp(-half / 500)
  }
  by_name <- code(my_decay)
  expect_length(by_name, 1)
  expect_match(by_name, "^# my_decay\n")
  expect_identical(weights_of(by_name), my_decay(distance))

  # made by a call, and as an object (do.call())
  decay <- function(range) function(x) exp(-x / range)
  expect_match(code(decay(500)), "^# decay\\(500\\)\n")
  expect_identical(weights_of(do.call(code, list(my_decay))), my_decay(distance))
})

test_that(".input_name() gives the file name without its folder, or the class of an object", {
  expect_identical(ihydro:::.input_name("C:/Users/someone/project/streams.shp"), "streams.shp")
  expect_identical(ihydro:::.input_name("streams.shp"), "streams.shp")
  expect_identical(ihydro:::.input_name(ihydro::ex_data("streams.shp")), "<SpatVector>")
  expect_identical(ihydro:::.input_name(sf::st_as_sf(ihydro::ex_data("streams.shp"))), "<sf>")
  expect_null(ihydro:::.input_name(NULL))
})

test_that(".record_versions() keeps one row per step, of its last run", {
  fp <- .flow_gpkg()$outfile
  ihydro:::.record_versions(fp, "trace_flowpaths")
  ihydro:::.record_versions(fp, "generate_pdist")
  # as if trace_flowpaths() had been run by an earlier version
  con <- DBI::dbConnect(RSQLite::SQLite(), fp)
  DBI::dbExecute(con, "UPDATE ihydro_versions SET ihydro = '0.0.1' WHERE step = 'trace_flowpaths'")
  DBI::dbDisconnect(con)
  versions <- function() {
    table <- ihydro::read_ihydro(ihydro::as.ihydro(fp), "ihydro_versions")
    table[order(table$step), ]
  }
  expect_identical(versions()$ihydro, c(as.character(utils::packageVersion("ihydro")), "0.0.1"))

  ihydro:::.record_versions(fp, "trace_flowpaths")
  expect_identical(versions()$step, c("generate_pdist", "trace_flowpaths"))
  expect_identical(versions()$ihydro, rep(as.character(utils::packageVersion("ihydro")), 2))
  expect_true(all(is.na(versions()$whitebox_tools))) # neither runs WhiteboxTools
  layers <- ihydro::ihydro_layers(ihydro::as.ihydro(fp))
  expect_identical(layers$data_group[layers$layer_name == "ihydro_versions"], "meta")
})

# ── With WhiteboxTools ───────────────────────────────────────────────────────

# A small part of the example DEM, a network of it, and a layer of interest
.small_dem <- function() {
  dem <- ihydro::ex_data("elev_ned_30m.tif")
  terra::crop(dem, terra::ext(dem) * 0.35)
}
.small_network <- function(...) {
  suppressWarnings(ihydro::process_hydrology(
    dem = .small_dem(),
    output_filename = tempfile(fileext = ".gpkg"),
    threshold = 200L,
    burn_streams = ihydro::ex_data("streams.shp"),
    ...
  ))
}
# The network without trimming is built once. Each test gets a copy of its own
.metadata_env <- new.env()
.plain_network <- function() {
  if (is.null(.metadata_env$plain)) {
    .metadata_env$plain <- .small_network()
  }
  fp <- tempfile(fileext = ".gpkg")
  file.copy(.metadata_env$plain$outfile, fp)
  ihydro::as.ihydro(fp)
}
.small_loi <- function() {
  landcover <- ihydro::ex_data("landuse_r.tif")
  names(landcover) <- "LC"
  ihydro::process_loi(
    dem = .small_dem(),
    num_inputs = list(landcover = landcover),
    output_filename = tempfile(fileext = ".gpkg")
  )
}
.as_list <- function(x, table) {
  table <- ihydro::read_ihydro(x, table)
  as.list(stats::setNames(table$value, table$setting))
}

test_that("every step stores its settings and its versions", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  streams <- tempfile("mapped_", fileext = ".shp")
  terra::writeVector(ihydro::ex_data("streams.shp"), streams)
  hydro <- ihydro::process_hydrology(
    dem = .small_dem(),
    output_filename = tempfile(fileext = ".gpkg"),
    threshold = 200L,
    burn_streams = streams,
    min_length = 100,
    stream_keep_thresh = 0.3,
    chunk_size = 150,
    stream_keep_burnbuff = 40,
    stream_keep_dembuff = 2,
    pwise_dist = TRUE,
    pwise_position = "midpoint"
  )

  settings <- .as_list(hydro, "flowdir_settings")
  expect_identical(settings$burn_streams, basename(streams)) # and not its folder
  expect_identical(settings$min_length, "100")
  expect_identical(
    settings[c("stream_keep_thresh", "chunk_size", "stream_keep_burnbuff", "stream_keep_dembuff")],
    list(stream_keep_thresh = "0.3", chunk_size = "150", stream_keep_burnbuff = "40", stream_keep_dembuff = "2")
  )
  # the stored fingerprint is that of the stored rasters
  expect_identical(
    settings$network_fingerprint,
    ihydro:::.flow_fingerprint(
      ihydro::read_ihydro(hydro, "dem_d8"),
      ihydro::read_ihydro(hydro, "dem_streams_d8_sub")
    )
  )
  expect_identical(.as_list(hydro, "pdist_settings"), list(position = "midpoint", pwise_all_links = "FALSE"))

  # distances that are computed again replace their settings
  ihydro::generate_pdist(hydro, position = "outlet", pwise_all_links = TRUE)
  expect_identical(.as_list(hydro, "pdist_settings"), list(position = "outlet", pwise_all_links = "TRUE"))

  versions <- ihydro::read_ihydro(hydro, "ihydro_versions")
  expect_setequal(versions$step, c("process_flowdir", "generate_vectors", "trace_flowpaths", "generate_pdist"))
  expect_identical(unique(versions$ihydro), as.character(utils::packageVersion("ihydro")))
  runs_whitebox <- versions$step %in% c("process_flowdir", "generate_vectors")
  expect_match(versions$whitebox_tools[runs_whitebox], "^[0-9]+[.][0-9]+")
  expect_true(all(is.na(versions$whitebox_tools[!runs_whitebox])))

  # the tables are metadata, not layers of interest
  layers <- ihydro::ihydro_layers(hydro)
  stored <- c("flowdir_settings", "pdist_settings", "ihydro_versions")
  expect_identical(unique(layers$data_group[layers$layer_name %in% stored]), "meta")
})

test_that("settings that were not used are not stored", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  plain <- ihydro::process_flowdir(
    dem = .small_dem(),
    threshold = 200L,
    output_filename = tempfile(fileext = ".gpkg")
  )
  expect_setequal(
    names(.as_list(plain, "flowdir_settings")),
    c("burn_method", "depression_corr", "threshold", "network_fingerprint")
  )
})

test_that("fasttrib_points() takes weights of the same network only", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)
  hydro <- .plain_network()
  rebuilt <- .small_network()
  trimmed <- .small_network(stream_keep_thresh = 0.5)

  loi <- .small_loi()
  expect_identical(ihydro::read_ihydro(loi, "ihydro_versions")$step, "process_loi")

  links <- ihydro::read_ihydro(hydro, "stream_links_attr")
  target <- links$link_id[which.max(links$USChnLn_Fr)]
  schemes <- c("iFLS", "iFLO")
  half_weight <- function(x) 1 / (1 + x / 1000)
  weights <- ihydro::prep_weights(
    hydro,
    tempfile(fileext = ".gpkg"),
    link_id = target,
    weighting_scheme = schemes,
    inv_function = half_weight
  )
  meta <- ihydro::read_ihydro(weights, "weight_meta")
  expect_equal(nrow(meta), 1)
  expect_equal(eval(parse(text = meta$inv_function))(c(0, 1000)), c(1, 0.5))
  expect_identical(ihydro::read_ihydro(weights, "ihydro_versions")$step, "prep_weights")

  attributes_of <- function(network, schemes, link_id = target) {
    ihydro::fasttrib_points(
      network,
      loi_file = loi,
      iDW_file = weights,
      link_id = link_id,
      weighting_scheme = schemes,
      loi_numeric_stats = "mean"
    )
  }
  from_weights <- attributes_of(hydro, schemes)
  expect_false(anyNA(from_weights))
  # the same network, built again
  expect_equal(attributes_of(rebuilt, schemes), from_weights)

  # The same DEM with the streams trimmed. The weights have a layer "iFLS" for
  # it too, and used to be taken.
  trimmed_link <- ihydro::read_ihydro(trimmed, "stream_links_attr")$link_id[1]
  expect_error(attributes_of(trimmed, "iFLS", trimmed_link), "another network")
  expect_error(attributes_of(trimmed, "iFLO", trimmed_link), "another network")
  # lumped attributes need no weights
  expect_no_error(attributes_of(trimmed, "lumped", trimmed_link))
})

test_that("a sampling point that was moved needs new outlet weights", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)
  hydro <- .plain_network()

  # two places on the longest link, for one site
  links <- ihydro::read_ihydro(hydro, "stream_links_attr")
  longest <- links$link_id[which.max(links$link_lngth)]
  cells <- merge(
    ihydro::read_ihydro(hydro, "stream_points"),
    ihydro::read_ihydro(hydro, "stream_points_attr")[, c("ID", "link_id", "USChnLn_Fr")],
    by = "ID"
  )
  cells <- cells[cells$link_id == longest, ]
  cells <- cells[order(cells$USChnLn_Fr), ]
  site_at <- function(share) {
    site <- cells[round(nrow(cells) * share), ]
    sf::st_sf(site = "A", geometry = sf::st_geometry(site))
  }
  network_with <- function(site) {
    hydro |>
      ihydro::generate_vectors(points = site, site_id_col = "site", snap_distance = 100) |>
      ihydro::trace_flowpaths()
  }

  # stream weights do not depend on the sampling points: made before there are any
  stream_weights <- ihydro::prep_weights(hydro, tempfile(fileext = ".gpkg"), weighting_scheme = "iFLS")
  network <- network_with(site_at(0.3))
  outlet_weights <- ihydro::prep_weights(
    network,
    tempfile(fileext = ".gpkg"),
    sample_points = "A",
    weighting_scheme = "iFLO"
  )
  loi <- .small_loi()
  attributes_of <- function(network, weights, scheme) {
    ihydro::fasttrib_points(
      network,
      loi_file = loi,
      iDW_file = weights,
      sample_points = "A",
      weighting_scheme = scheme,
      loi_numeric_stats = "mean"
    )
  }
  link_before <- attributes_of(network, outlet_weights, "iFLO")$link_id
  expect_no_error(attributes_of(network, stream_weights, "iFLS"))

  moved <- network_with(site_at(0.7))
  expect_identical(attributes_of(moved, stream_weights, "iFLS")$link_id, link_before) # the same link ID
  expect_error(attributes_of(moved, outlet_weights, "iFLO"), "not where they were")
})
