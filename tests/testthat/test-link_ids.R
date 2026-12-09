# Link IDs are numbers in the rasters and in some layers, and text in the
# flow path tables and in everything returned by read_ihydro(). They must be
# spelled the same way wherever they are turned into text.

test_that(".link_id_chr() writes whole numbers in full", {
  # as.character() gives "1e+05", "2e+05", "1e+15"
  expect_equal(
    ihydro:::.link_id_chr(c(100000, 200000, 123456, 1e15, 7)),
    c("100000", "200000", "123456", "1000000000000000", "7")
  )
  # links split at sampling points
  expect_equal(
    ihydro:::.link_id_chr(c(10.1, 10.01, 10.10, 100000.2)),
    c("10.1", "10.01", "10.1", "100000.2")
  )
  expect_equal(ihydro:::.link_id_chr(c(100000L, 5L)), c("100000", "5"))
  expect_equal(ihydro:::.link_id_chr(c(1, NA, 2.5)), c("1", NA, "2.5"))
  # text, such as site IDs, is not changed
  expect_equal(ihydro:::.link_id_chr(c("1e+05", "A-01", NA)), c("1e+05", "A-01", NA))
  expect_equal(ihydro:::.link_id_chr(numeric(0)), character(0))
  # everything else is as as.character() gives it
  x <- c(1:2000, 1:2000 + 0.1, 1:2000 + 0.25)
  expect_equal(ihydro:::.link_id_chr(x), as.character(x))
})

test_that("read_ihydro() returns link_id as text from layers and tables", {
  # sf, terra and SQLite read link_id back as a number when it was stored as
  # one, whatever it was before it was written
  fp <- tempfile(fileext = ".gpkg")
  on.exit(unlink(fp), add = TRUE)
  ids <- c(100000, 200000, 10.1, 7)
  points <- function(n) {
    sf::st_sfc(lapply(seq_len(n), function(i) sf::st_point(c(i, i))), crs = 32617)
  }
  sf::write_sf(sf::st_sf(link_id = ids, geom = points(4)), fp, layer = "stream_links")
  sf::write_sf(sf::st_sf(link_id = c(100000L, 7L), geom = points(2)), fp, layer = "Subbasins_poly")
  con <- DBI::dbConnect(RSQLite::SQLite(), fp)
  DBI::dbWriteTable(con, "stream_points_attr", data.frame(ID = 1:4, link_id = ids))
  DBI::dbWriteTable(
    con,
    "stream_links_attr",
    data.frame(link_id = c("100000", "200000", "10.1", "7"))
  )
  DBI::dbDisconnect(con)
  x <- ihydro::as_ihydro(fp)

  expected <- c("100000", "200000", "10.1", "7")
  expect_identical(ihydro::read_ihydro(x, "stream_links")$link_id, expected)
  expect_identical(ihydro::read_ihydro(x, "Subbasins_poly")$link_id, c("100000", "7"))
  expect_identical(ihydro::read_ihydro(x, "stream_points_attr")$link_id, expected)
  expect_identical(ihydro::read_ihydro(x, "stream_links_attr")$link_id, expected)
})

# A network of two tributaries, as .trace_link_flowpaths() reads it:
#   trib 1: `top` -> `outlet` -> out of the network
#   trib 2: `side` joins `outlet`
.toy_links <- function(top, outlet, side) {
  data.frame(
    link_id = c(top, outlet, side),
    trib_id = c(1, 1, 2),
    link_lngth = 100,
    sbbsn_area = 1,
    USChnLn_Fr = c(100, 200, 100),
    uslink_id1 = c(NA, top, NA),
    ustrib_id1 = c(NA, 1, NA),
    uslink_id2 = c(NA, side, NA),
    ustrib_id2 = c(NA, 2, NA),
    dslink_id1 = c(outlet, NA, outlet),
    dstrib_id1 = c(1, NA, 1)
  )
}

.trace_toy <- function(links) {
  db <- tempfile(fileext = ".gpkg")
  on.exit(unlink(db), add = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  stored <- links
  stored$link_id <- ihydro:::.link_id_chr(stored$link_id)
  DBI::dbWriteTable(con, "stream_links_attr", stored)
  DBI::dbDisconnect(con)

  suppressWarnings(ihydro:::.trace_link_flowpaths(links, db, "link_id"))

  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  on.exit(DBI::dbDisconnect(con), add = TRUE, after = FALSE)
  list(
    ds = DBI::dbGetQuery(con, "SELECT origin_link_id, destination_link_id FROM ds_flowpaths"),
    us = DBI::dbGetQuery(con, "SELECT pour_point_id, origin_link_id FROM us_flowpaths")
  )
}

test_that("flow paths are complete for link IDs that as.character() abbreviates", {
  future::plan(future::sequential)
  below <- function(fp, id) sort(fp$ds$destination_link_id[fp$ds$origin_link_id == id])
  above <- function(fp, id) sort(fp$us$origin_link_id[fp$us$pour_point_id == id])

  # IDs 100000, 200000 and 300000 were stored as "1e+05", ..., and the path
  # of `side` stopped at itself: its downstream link was not found
  fp <- .trace_toy(.toy_links(top = 200000, outlet = 100000, side = 300000))
  expect_setequal(unique(fp$ds$origin_link_id), c("100000", "200000", "300000"))
  expect_equal(below(fp, "300000"), c("100000", "300000"))
  expect_equal(below(fp, "200000"), c("100000", "200000"))
  expect_equal(below(fp, "100000"), "100000")
  expect_equal(above(fp, "100000"), c("100000", "200000", "300000"))

  # the same network with ordinary IDs, and with links split at sampling points
  fp <- .trace_toy(.toy_links(top = 2, outlet = 1, side = 3))
  expect_equal(below(fp, "3"), c("1", "3"))
  expect_equal(above(fp, "1"), c("1", "2", "3"))
  fp <- .trace_toy(.toy_links(top = 10.1, outlet = 10, side = 11.01))
  expect_equal(below(fp, "11.01"), c("10", "11.01"))
  expect_equal(above(fp, "10"), c("10", "10.1", "11.01"))
})

test_that("tracing stops with an error when tributaries do not drain to an outlet", {
  future::plan(future::sequential)
  # trib 1 is an outlet; tribs 2 and 3 flow into each other
  links <- data.frame(
    link_id = c(1, 2, 3),
    trib_id = c(1, 2, 3),
    link_lngth = 100,
    sbbsn_area = 1,
    USChnLn_Fr = 100,
    uslink_id1 = c(NA, 3, 2),
    ustrib_id1 = c(NA, 3, 2),
    dslink_id1 = c(NA, 3, 2),
    dstrib_id1 = c(NA, 3, 2)
  )
  # it used to loop without end
  expect_error(.trace_toy(links), "Could not trace")
})

test_that("a rebuilt network has text link IDs everywhere, and one set of unnested groups", {
  skip_on_cran()
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)
  dem <- ihydro::ex_data("elev_ned_30m.tif")
  x <- ihydro::process_flowdir(
    dem = terra::crop(dem, terra::ext(dem) * 0.35),
    threshold = 200L,
    depression_corr = "breach",
    output_filename = tempfile(fileext = ".gpkg")
  )
  x <- suppressWarnings(ihydro::trace_flowpaths(ihydro::generate_vectors(x)))

  links <- ihydro::read_ihydro(x, "stream_links_attr")$link_id
  expect_type(links, "character")
  for (layer in c("stream_links", "stream_lines", "Subbasins_poly", "stream_points_attr", "unnest_catchment")) {
    ids <- ihydro::read_ihydro(x, layer)$link_id
    expect_type(ids, "character")
    expect_true(all(ids %in% links), info = layer)
  }
  fp <- ihydro::read_ihydro(x, "us_flowpaths")
  expect_setequal(unique(fp$pour_point_id), links)
  expect_setequal(unique(fp$origin_link_id), links)

  # trace_flowpaths() used to add a second set of groups when run again
  groups <- ihydro::read_ihydro(x, "unnest_catchment")
  expect_equal(nrow(groups), length(links))
  x <- suppressWarnings(ihydro::trace_flowpaths(x))
  again <- ihydro::read_ihydro(x, "unnest_catchment")
  expect_equal(nrow(again), length(links))
  expect_false(any(duplicated(again$link_id)))
})

test_that("requested targets that are not in the network are reported", {
  fp <- tempfile(fileext = ".gpkg")
  on.exit(unlink(fp), add = TRUE)
  sf::write_sf(
    sf::st_sf(link_id = c(1, 2, 2.1), geom = sf::st_sfc(lapply(1:3, function(i) sf::st_point(c(i, i))), crs = 32617)),
    fp,
    layer = "stream_links"
  )
  con <- DBI::dbConnect(RSQLite::SQLite(), fp)
  DBI::dbWriteTable(con, "site_id_col", data.frame(site_id_col = "site_id"))
  DBI::dbWriteTable(
    con,
    "stream_links_attr",
    data.frame(link_id = c("1", "2", "2.1"), site_id = c(NA, NA, "A"))
  )
  DBI::dbDisconnect(con)
  targets <- function(...) ihydro:::.resolve_targets(ihydro::as_ihydro(fp), ...)

  expect_equal(targets()$link_id, c("1", "2", "2.1"))
  expect_equal(targets(link_id = c(2, 1))$link_id, c("1", "2"))
  expect_equal(targets(sample_points = "A")$link_id, "2.1")
  expect_equal(sort(targets(sample_points = "A", link_id = "1")$link_id), c("1", "2.1"))

  # they used to be dropped without a message
  expect_warning(some <- targets(link_id = c("1", "800")), "not in the stream network")
  expect_equal(some$link_id, "1")
  expect_warning(targets(sample_points = c("A", "B")), "sample_points")
  # ... and a request with none left failed later, with an error about the database
  expect_error(targets(link_id = "800"), "None of the requested targets")
  expect_error(targets(sample_points = "B"), "None of the requested targets")
})

test_that(".rasterize_subbasins() finds subbasins whose link ID is a round number", {
  # `Subbasins_poly` stores link_id as a number. Read back and spelled with
  # as.character(), link 100000 is "1e+05": it did not match the "100000" it
  # was asked for by, and the subbasin was left out of the weights and
  # attributes without a message.
  fp <- tempfile(fileext = ".gpkg")
  path <- tempfile(fileext = ".tif")
  on.exit(unlink(c(fp, path)), add = TRUE)
  square <- function(x0) {
    sf::st_polygon(list(cbind(x0 + c(0, 10, 10, 0, 0), c(0, 0, 10, 10, 0))))
  }
  ids <- c(100000, 7, 2000000, 10.1)
  sf::write_sf(
    sf::st_sf(
      link_id = ids,
      geom = sf::st_sfc(lapply(c(0, 10, 20, 30), square), crs = 32617)
    ),
    fp,
    layer = "Subbasins_poly"
  )
  template <- terra::rast(
    xmin = 0, xmax = 40, ymin = 0, ymax = 10,
    resolution = 1, crs = "EPSG:32617"
  )

  asked <- ihydro:::.link_id_chr(ids)
  out <- ihydro:::.rasterize_subbasins(fp, asked, template, path)

  expect_false(anyNA(out$bbox))
  expect_equal(unname(out$bbox[, "xmin"]), c(0, 10, 20, 30))
  # every subbasin has its cells, under its position in `asked`
  cells <- terra::values(terra::rast(path), mat = FALSE)
  expect_equal(as.vector(table(cells)), rep(100L, 4))
  expect_equal(sort(unique(cells)), 1:4)
})

test_that(".vectorise_split_links() tells the pieces of a link with a large ID apart", {
  # WhiteboxTools stores rasters as single precision numbers, in which
  # 140000.01 and 140000.02 are the same number: rasterised by their IDs, two
  # pieces of a split link came back as one, and a piece had no line.
  skip_on_cran()
  skip_if_not_installed("whitebox")
  skip_if_not(whitebox::check_whitebox_binary(silent = TRUE), "no WhiteboxTools binary")
  wd <- tempfile("split_links")
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  wbt_verbose <- getOption("whitebox.verbose")
  on.exit(options(whitebox.verbose = wbt_verbose), add = TRUE)
  options(whitebox.verbose = FALSE)

  # A plane that drains east, with a stream along its middle row
  dem <- terra::rast(
    xmin = 0, xmax = 300, ymin = 0, ymax = 50,
    resolution = 10, crs = "EPSG:32617"
  )
  dem <- terra::init(dem, "x") * -1 + 1000
  ihydro:::.write_wbt_raster(dem, file.path(wd, "dem_final.tif"))
  whitebox::wbt_d8_pointer(
    dem = file.path(wd, "dem_final.tif"),
    output = file.path(wd, "dem_d8.tif")
  )

  # the stream cells, from upstream to downstream, in pieces of 6 cells
  ids <- c(140000.01, 140000.02, 140000.03, 2200000, 2200000.1)
  stream_cells <- terra::cellFromRowCol(dem, 3, 1:30)
  stream_points <- sf::st_as_sf(
    data.frame(
      link_id = rep(ids, each = 6),
      terra::xyFromCell(dem, stream_cells)
    ),
    coords = c("x", "y"),
    crs = 32617
  )

  lines <- ihydro:::.vectorise_split_links(stream_points, wd, sf::st_crs(32617))

  expect_setequal(lines$link_id, ids)
  expect_equal(anyDuplicated(lines$link_id), 0)
  # each line is where the cells of its piece are
  x_cells <- tapply(sf::st_coordinates(stream_points)[, "X"], stream_points$link_id, range)
  for (i in seq_len(nrow(lines))) {
    x_line <- range(sf::st_coordinates(lines[i, ])[, "X"])
    x_piece <- x_cells[[ihydro:::.link_id_chr(lines$link_id[i])]]
    # a line starts in its piece, and ends in it or in the cell below it
    expect_gte(x_line[1], x_piece[1] - 1e-6)
    expect_lte(x_line[2], x_piece[2] + 10 + 1e-6)
  }
})
