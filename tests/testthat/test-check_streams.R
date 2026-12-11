# Tests for check_streams(): the defects of a mapped stream layer

.ln <- function(...) sf::st_linestring(rbind(...))
.net <- function(...) sf::st_sf(geometry = sf::st_sfc(..., crs = 32617))

# Seven lines that flow to one outlet at (0, 0), digitized downstream
.tree_lines <- function() {
  list(
    .ln(c(-200, 400), c(-100, 300)),
    .ln(c(0, 400), c(-100, 300)),
    .ln(c(-100, 300), c(0, 200)),
    .ln(c(100, 300), c(0, 200)),
    .ln(c(0, 200), c(0, 100)),
    .ln(c(200, 200), c(0, 100)),
    .ln(c(0, 100), c(0, 0))
  )
}
.flip <- function(line) sf::st_linestring(line[nrow(line):1, ])
.count <- function(checked, check) checked$summary$n[checked$summary$check == check]

test_that("a clean network has no problems", {
  checked <- check_streams(do.call(.net, .tree_lines()), tolerance = 10)
  expect_s3_class(checked, "ihydro_stream_check")
  for (check in c("gaps", "missing_nodes", "crossings", "duplicates", "loops", "reversed")) {
    expect_equal(.count(checked, check), 0, info = check)
  }
  expect_equal(.count(checked, "lines"), 7)
  expect_equal(.count(checked, "parts"), 1)
  expect_match(checked$summary$detail[checked$summary$check == "direction"], "downstream")
  expect_false(any(checked$lines$in_loop))
  expect_false(any(checked$lines$reversed))

  # four heads and one outlet, the outlet at (0, 0)
  expect_equal(sort(checked$ends$role), c("head", "head", "head", "head", "outlet"))
  outlet <- sf::st_coordinates(checked$ends[checked$ends$role == "outlet", ])
  expect_equal(unname(outlet[1, ]), c(0, 0))
  expect_no_error(suppressMessages(print(checked)))
})

test_that("a line digitized against the others is found", {
  lines <- .tree_lines()
  lines[[4]] <- .flip(lines[[4]])
  checked <- check_streams(do.call(.net, lines), tolerance = 10)
  expect_equal(which(checked$lines$reversed), 4)
  expect_equal(.count(checked, "reversed"), 1)
})

test_that("lines digitized upstream are recognised, and are not all reversed", {
  checked <- check_streams(do.call(.net, lapply(.tree_lines(), .flip)), tolerance = 10)
  expect_match(checked$summary$detail[checked$summary$check == "direction"], "upstream")
  expect_equal(.count(checked, "reversed"), 0)
  outlet <- sf::st_coordinates(checked$ends[checked$ends$role == "outlet", ])
  expect_equal(unname(outlet[1, ]), c(0, 0))

  # one line of them digitized downstream is the odd one out
  lines <- lapply(.tree_lines(), .flip)
  lines[[4]] <- .flip(lines[[4]])
  expect_equal(which(check_streams(do.call(.net, lines), tolerance = 10)$lines$reversed), 4)
})

test_that("the DEM decides the direction where the lines alone cannot", {
  # two lines out of a node and one into it: a confluence with one line
  # reversed, or a fork. Elevation falls to the south.
  dem <- terra::rast(nrows = 30, ncols = 30, xmin = -150, xmax = 150, ymin = -50, ymax = 250, crs = "EPSG:32617")
  terra::values(dem) <- terra::yFromCell(dem, seq_len(terra::ncell(dem)))
  lines <- .net(
    .ln(c(-100, 200), c(0, 100)),
    .ln(c(0, 100), c(100, 200)),
    .ln(c(0, 100), c(0, 0))
  )
  checked <- check_streams(lines, dem = dem)
  expect_equal(checked$tolerance, 10)
  expect_match(checked$summary$detail[checked$summary$check == "direction"], "downstream")
  expect_equal(which(checked$lines$reversed), 2)
  outlet <- sf::st_coordinates(checked$ends[which(checked$ends$role == "outlet"), ])
  expect_equal(unname(outlet[1, ]), c(0, 0))
})

test_that("an end that nearly touches another line is a gap", {
  lines <- .tree_lines()
  lines[[4]] <- .ln(c(100, 300), c(4, 203)) # stops 5 short of the junction
  checked <- check_streams(do.call(.net, lines), tolerance = 10)
  expect_equal(.count(checked, "gaps"), 1)
  expect_equal(.count(checked, "parts"), 2)
  expect_equal(.count(checked, "parts_snapped"), 1)
  gap <- checked$issues[checked$issues$issue == "gap", ]
  expect_equal(gap$line_id, 4)
  expect_equal(gap$distance, 5)
  expect_equal(sum(checked$ends$type == "gap"), 1)
  # the line across the gap is still assessed with the others
  expect_false(any(checked$lines$reversed))

  # not within a smaller tolerance
  expect_equal(.count(check_streams(do.call(.net, lines), tolerance = 4), "gaps"), 0)
})

test_that("a short headwater line is not a gap", {
  lines <- c(.tree_lines(), list(.ln(c(3, 152), c(0, 150))))
  lines[[5]] <- .ln(c(0, 200), c(0, 150))
  lines <- c(lines, list(.ln(c(0, 150), c(0, 100))))
  checked <- check_streams(do.call(.net, lines), tolerance = 10)
  expect_equal(.count(checked, "gaps"), 0)
  expect_equal(.count(checked, "parts"), 1)
})

test_that("loops, crossings, missing nodes and duplicates are found", {
  braid <- .net(
    .ln(c(0, 300), c(0, 200)),
    .ln(c(0, 200), c(-50, 150), c(0, 100)),
    .ln(c(0, 200), c(50, 150), c(0, 100)),
    .ln(c(0, 100), c(0, 0))
  )
  checked <- check_streams(braid, tolerance = 10)
  expect_equal(.count(checked, "loops"), 1)
  expect_equal(checked$lines$in_loop, c(FALSE, TRUE, TRUE, FALSE))
  # the lines of a loop are not assessed for direction
  expect_equal(is.na(checked$lines$reversed), c(FALSE, TRUE, TRUE, FALSE))

  crossed <- .net(
    .ln(c(-100, 100), c(100, 100)),
    .ln(c(0, 200), c(0, 0)),
    .ln(c(50, 300), c(50, 100)),
    .ln(c(0, 200), c(0, 0))
  )
  checked <- check_streams(crossed, tolerance = 10)
  expect_equal(.count(checked, "missing_nodes"), 1)
  expect_equal(.count(checked, "duplicates"), 1)
  crossing <- checked$issues[checked$issues$issue == "crossing", ]
  expect_true(all(sf::st_coordinates(crossing)[, 1] == 0 & sf::st_coordinates(crossing)[, 2] == 100))
  no_node <- checked$issues[checked$issues$issue == "no_node", ]
  expect_equal(c(no_node$line_id, no_node$other_line_id), c(3, 1))
})

test_that("multi-part features are split and empty lines dropped", {
  multi <- sf::st_sf(
    geometry = sf::st_sfc(
      sf::st_multilinestring(list(rbind(c(0, 200), c(0, 100)), rbind(c(0, 100), c(0, 0)))),
      .ln(c(50, 50), c(50, 50)),
      crs = 32617
    )
  )
  checked <- check_streams(multi, tolerance = 10)
  expect_equal(.count(checked, "lines"), 2)
  expect_equal(.count(checked, "multipart"), 1)
  expect_equal(.count(checked, "dropped"), 1)
  expect_equal(checked$lines$feature, c(1, 1))
})

test_that("check_streams() validates its input", {
  lines <- do.call(.net, .tree_lines())
  expect_error(check_streams(lines), "tolerance")
  expect_error(check_streams(lines, tolerance = -1), "tolerance")
  expect_error(check_streams(sf::st_transform(lines, 4326), tolerance = 10), "projected")
  points <- sf::st_cast(lines, "POINT", warn = FALSE)
  expect_error(check_streams(points, tolerance = 10), "lines")
})

test_that(".bfs() gives the number of edges to the nearest root", {
  # a path 1 - 2 - 3 - 4 and a separate edge 5 - 6
  found <- ihydro:::.bfs(6, a = c(1, 2, 3, 5), b = c(2, 3, 4, 6), roots = c(1, 6))
  expect_equal(found$level, c(0, 1, 2, 3, 1, 0))
  expect_equal(found$parent, c(NA, 1, 2, 3, 6, NA))
  expect_equal(found$parent_edge, c(NA, 1, 2, 3, 4, NA))
  # an unreached node has no level
  expect_true(is.na(ihydro:::.bfs(3, a = 1, b = 2, roots = 1)$level[3]))
})

test_that("check_streams() runs on the example streams", {
  skip_on_cran()
  checked <- check_streams(ihydro::ex_data("streams.shp"), dem = ihydro::ex_data("elev_ned_30m.tif"))
  expect_equal(checked$tolerance, 30)
  expect_equal(nrow(checked$lines), .count(checked, "lines"))
  expect_setequal(checked$issues$issue, c("gap", "no_node", "crossing"))
  expect_equal(.count(checked, "gaps"), sum(checked$ends$type == "gap"))
  expect_true(all(checked$issues$distance <= checked$tolerance))
})
