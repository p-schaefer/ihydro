# The helpers that follow the D8 flow from cell to cell: the links above and
# below a link, and the pieces a link is cut into for trimming. Each is
# checked on a network small enough to work out by hand.

.toy_raster <- function(values, nrow, ncol, res = 10) {
  terra::rast(
    matrix(values, nrow = nrow, ncol = ncol, byrow = TRUE),
    extent = terra::ext(0, ncol * res, 0, nrow * res),
    crs = "EPSG:32617"
  )
}

# Two headwater cells (1 and 3) meet in cell 5; the stream runs south from
# there and leaves the grid below cell 11.
#    1 . 3        whitebox D8 pointer: 4 = SE, 16 = SW, 8 = S
#    . 5 .
#    . 8 .
#    . 11 .
.toy_d8 <- function() {
  .toy_raster(
    c(
      4, NA, 16,
      NA, 8, NA,
      NA, 8, NA,
      NA, 8, NA
    ),
    nrow = 4,
    ncol = 3
  )
}

.toy_points <- function(d8, cell, link_id, trib_id) {
  xy <- terra::xyFromCell(d8, cell)
  sf::st_as_sf(
    data.frame(link_id = link_id, trib_id = trib_id, x = xy[, 1], y = xy[, 2]),
    coords = c("x", "y"),
    crs = 32617
  )
}

test_that(".d8_downstream_index() finds the stream cell each cell drains to", {
  d8 <- .toy_d8()
  cells <- c(1, 3, 5, 8, 11)
  expect_equal(ihydro:::.d8_downstream_index(cells, d8), c(3, 3, 4, 5, NA))
  # a cell that drains to a cell outside the set
  expect_equal(ihydro:::.d8_downstream_index(c(1, 8), d8), c(NA_integer_, NA_integer_))
})

test_that(".adjacent_links() reads the neighbours from the steps between links", {
  d8 <- .toy_d8()
  points <- .toy_points(
    d8,
    cell = c(1, 3, 5, 8, 11),
    link_id = c(1, 2, 3, 3, 3),
    trib_id = c(1, 2, 1, 1, 1)
  )
  adj <- ihydro:::.adjacent_links(points, d8)

  # both headwater links flow into link 3, numbered by the position of their
  # last cell (cell 1 before cell 3)
  expect_equal(
    as.data.frame(adj$upstream),
    data.frame(
      link_id = 3,
      trib_id = 1,
      ustrib_id1 = 1,
      ustrib_id2 = 2,
      uslink_id1 = 1,
      uslink_id2 = 2
    )
  )
  expect_equal(
    as.data.frame(adj$downstream),
    data.frame(
      link_id = c(1, 2),
      trib_id = c(1, 2),
      dstrib_id1 = c(1, 1),
      dslink_id1 = c(3, 3)
    )
  )
})

test_that(".adjacent_links() follows links that were split at a sampling point", {
  d8 <- .toy_d8()
  # link 3 is cut below cell 5: the piece above the point is 3.1
  points <- .toy_points(
    d8,
    cell = c(1, 3, 5, 8, 11),
    link_id = c(1, 2, 3.1, 3, 3),
    trib_id = c(1, 2, 1, 1, 1)
  )
  adj <- ihydro:::.adjacent_links(points, d8)

  up <- as.data.frame(adj$upstream)
  expect_equal(up$link_id, c(3.1, 3))
  expect_equal(up$uslink_id1, c(1, 3.1))
  expect_equal(up$uslink_id2, c(2, NA))
  down <- as.data.frame(adj$downstream)
  expect_equal(down$link_id, c(1, 2, 3.1))
  expect_equal(down$dslink_id1, c(3.1, 3.1, 3))
})

test_that(".adjacent_links() gives empty tables for a single link", {
  d8 <- .toy_d8()
  points <- .toy_points(d8, cell = c(5, 8, 11), link_id = c(7, 7, 7), trib_id = c(1, 1, 1))
  adj <- ihydro:::.adjacent_links(points, d8)
  expect_equal(nrow(adj$upstream), 0)
  expect_equal(nrow(adj$downstream), 0)
})

# One row of 12 cells flowing east (pointer 2), 10 m cells. Link 1 is cells
# 1 to 10 (10 steps, 100 m); link 2 is cells 11 and 12, and leaves the grid.
.toy_row <- function() {
  list(
    links = .toy_raster(c(rep(1, 10), 2, 2), nrow = 1, ncol = 12),
    d8 = .toy_raster(rep(2, 12), nrow = 1, ncol = 12),
    accum = .toy_raster(1:12, nrow = 1, ncol = 12)
  )
}

test_that(".stream_link_pieces() cuts links into pieces of equal length", {
  r <- .toy_row()
  pieces <- ihydro:::.stream_link_pieces(r$links, r$d8, r$accum, piece_length = 30)

  # link 1: 100 m in round(100 / 30) = 3 pieces; link 2: one piece
  expect_equal(pieces$link, c(1, 1, 1, 2))
  expect_equal(pieces$piece, c(1, 2, 3, 1))
  # the cell goes with the piece that holds the middle of its step
  expect_equal(pieces$cells$cell, 1:12)
  expect_equal(pieces$cells$piece_index, c(1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 4, 4))

  # a piece's line runs to the centre of the cell its last cell drains to, so
  # the pieces of a link join end to end and add up to the link
  x <- lapply(pieces$lines, function(line) sf::st_coordinates(line)[, "X"])
  expect_equal(x[[1]], c(5, 15, 25, 35))
  expect_equal(x[[2]], c(35, 45, 55, 65, 75))
  expect_equal(x[[3]], c(75, 85, 95, 105))
  # the last cell of link 2 drains off the grid: no step
  expect_equal(x[[4]], c(105, 115))
  expect_equal(sum(as.numeric(sf::st_length(pieces$lines[1:3]))), 100)
})

test_that(".stream_link_pieces() keeps short links whole, whatever the piece length", {
  r <- .toy_row()
  long <- ihydro:::.stream_link_pieces(r$links, r$d8, r$accum, piece_length = 250)
  expect_equal(long$link, c(1, 2))
  expect_equal(long$cells$piece_index, c(rep(1, 10), 2, 2))

  # pieces shorter than a cell: one cell each
  short <- ihydro:::.stream_link_pieces(r$links, r$d8, r$accum, piece_length = 1)
  expect_equal(short$piece[short$link == 1], 1:10)
  expect_equal(short$cells$piece_index[1:10], 1:10)
})

test_that(".stream_link_pieces() orders the cells of a link by the flow, not by cell number", {
  # the same row flowing west (pointer 32): cell 12 is the upstream end
  links <- .toy_raster(rep(1, 12), nrow = 1, ncol = 12)
  d8 <- .toy_raster(rep(32, 12), nrow = 1, ncol = 12)
  accum <- .toy_raster(12:1, nrow = 1, ncol = 12)
  pieces <- ihydro:::.stream_link_pieces(links, d8, accum, piece_length = 55)
  expect_equal(pieces$piece, c(1, 2))
  expect_equal(pieces$cells$cell, 12:1)
  # 11 steps (110 m) in 2 pieces of 55 m. The middle of the sixth step is at
  # 55 m, on the boundary, and goes with the second piece
  expect_equal(pieces$cells$piece_index, c(rep(1, 5), rep(2, 7)))
  expect_equal(sf::st_coordinates(pieces$lines[[1]])[1, "X"], c(X = 115))
})

test_that("a stream cell that drains nowhere is a piece of its own, and can be scored", {
  links <- .toy_raster(c(NA, 5, NA), nrow = 1, ncol = 3)
  d8 <- .toy_raster(c(NA, 0, NA), nrow = 1, ncol = 3)
  accum <- .toy_raster(c(1, 1, 1), nrow = 1, ncol = 3)
  pieces <- ihydro:::.stream_link_pieces(links, d8, accum, piece_length = 250)
  expect_equal(pieces$link, 5)
  expect_equal(pieces$piece, 1)
  expect_s3_class(pieces$lines[[1]], "POINT")

  buffers <- ihydro:::.buffer_pieces(sf::st_set_crs(pieces$lines, 32617), 2)
  expect_equal(as.numeric(sf::st_area(buffers)), pi * 2^2, tolerance = 0.02)
})

test_that("flag and path checks name the argument", {
  f <- function(verbose) ihydro:::.check_flag(verbose)
  expect_silent(f(TRUE))
  expect_error(f("yes"), "`verbose` must be `TRUE` or `FALSE`", fixed = TRUE)

  g <- function(output_filename, new = FALSE) ihydro:::.check_gpkg_path(output_filename, new = new)
  expect_error(g("x.shp"), "`output_filename` must end in", fixed = TRUE)
  existing <- tempfile(fileext = ".gpkg")
  file.create(existing)
  on.exit(unlink(existing), add = TRUE)
  expect_silent(g(existing))
  expect_error(g(existing, new = TRUE), "`output_filename` already exists", fixed = TRUE)
})

test_that("tool options are put back when the calling function exits", {
  skip_if_not_installed("whitebox")
  before <- options()[grepl("^whitebox\\.", names(options()))]
  wd <- tempfile()
  dir.create(wd)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  inside <- (function() {
    ihydro:::.local_tool_options(wd, compress = TRUE)
    getOption("whitebox.wd")
  })()
  expect_equal(normalizePath(inside), normalizePath(wd))
  after <- options()[grepl("^whitebox\\.", names(options()))]
  expect_identical(after, before)
})
