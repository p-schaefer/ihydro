# .nearest_within() snaps sites to stream cells (the join of sf::st_join() in
# .snap_points_to_streams()). Checked against every distance, by brute force.

.brute_nearest <- function(x, y, maxdist) {
  d <- matrix(as.numeric(sf::st_distance(x, y)), nrow(x))
  lapply(seq_len(nrow(x)), function(i) {
    j <- which.min(d[i, ])
    if (d[i, j] <= maxdist) j else integer(0)
  })
}

.random_points <- function(n, crs = 32617) {
  sf::st_as_sf(
    data.frame(x = 5e5 + stats::runif(n, 0, 3000), y = 4e6 + stats::runif(n, 0, 3000)),
    coords = c("x", "y"),
    crs = crs
  )
}

test_that(".nearest_within() finds the nearest feature within maxdist (projected)", {
  set.seed(20261213)
  y <- .random_points(400)
  x <- .random_points(60)
  for (maxdist in c(10, 50, 1e9)) {
    expect_identical(
      ihydro:::.nearest_within(x, y, maxdist),
      .brute_nearest(x, y, maxdist),
      label = paste("maxdist", maxdist)
    )
  }
})

test_that(".nearest_within() uses metres for longitude/latitude", {
  set.seed(20261214)
  y <- sf::st_transform(.random_points(400), 4326)
  x <- sf::st_transform(.random_points(60), 4326)
  for (maxdist in c(10, 50, 1e9)) {
    expect_identical(
      ihydro:::.nearest_within(x, y, maxdist),
      .brute_nearest(x, y, maxdist),
      label = paste("maxdist", maxdist)
    )
  }
})

test_that(".nearest_within() works as the join of sf::st_join()", {
  set.seed(20261215)
  y <- .random_points(50)
  y$ID <- seq_len(nrow(y))
  x <- .random_points(10)
  x$site_id <- letters[1:10]
  joined <- sf::st_join(x, y, join = ihydro:::.nearest_within, maxdist = 80)
  expected <- vapply(.brute_nearest(x, y, 80), function(j) if (length(j)) j else NA_integer_, 1L)
  expect_identical(nrow(joined), 10L) # one row per site, matched or not
  expect_identical(joined$site_id, x$site_id)
  expect_identical(joined$ID, expected)
})

test_that(".nearest_within() handles empty inputs", {
  y <- .random_points(5)
  expect_identical(ihydro:::.nearest_within(y[0, ], y, 10), list())
  expect_identical(ihydro:::.nearest_within(y, y[0, ], 10), rep(list(integer(0)), 5))
})
