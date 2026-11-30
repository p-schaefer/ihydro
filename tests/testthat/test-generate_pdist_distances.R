# Pairwise in-stream distances from generate_pdist() on a small synthetic
# network with known lengths:
#
#   A (100) -> X (50) --\
#                        J (40) --\
#   B (70) -------------/          K (30, outlet)
#   D (20) -----------------------/
#
# X and B meet at the confluence at the top of J; J and D meet at the top of K.
# A, B and D end at sampling points, so (as generate_vectors() numbers them)
# they have decimal link_ids; `sampled = FALSE` gives every link an integer id.

.pdist_net <- function(sampled = TRUE) {
  data.frame(
    name = c("A", "X", "B", "J", "K", "D"),
    link_id = if (sampled) c("1.1", "2", "3.1", "4", "5", "6.1") else as.character(1:6),
    link_lngth = c(100, 50, 70, 40, 30, 20),
    ds = c("X", "J", "J", "K", NA, "K"),
    sbbsn_area = c(10, 5, 8, 4, 3, 2)
  )
}

# Write the tables generate_pdist() reads to a GeoPackage and return an ihydro
# object for it.
.pdist_gpkg <- function(net = .pdist_net()) {
  id <- stats::setNames(net$link_id, net$name)
  chain <- function(x) {
    v <- x
    while (!is.na(net$ds[net$name == x])) {
      x <- net$ds[net$name == x]
      v <- c(v, x)
    }
    unname(id[v])
  }
  ds_fp <- do.call(rbind, lapply(net$name, function(x) {
    data.frame(destination_link_id = chain(x), origin_link_id = id[[x]])
  }))
  us_fp <- data.frame(
    pour_point_id = ds_fp$destination_link_id,
    origin_link_id = ds_fp$origin_link_id
  )
  attr <- data.frame(
    link_id = net$link_id,
    link_lngth = net$link_lngth,
    sbbsn_area = net$sbbsn_area,
    site_id = c("s1", NA, "s3", NA, NA, "s6")
  )

  gp <- tempfile(fileext = ".gpkg")
  con <- DBI::dbConnect(RSQLite::SQLite(), gp)
  on.exit(DBI::dbDisconnect(con))
  DBI::dbWriteTable(con, "stream_links_attr", attr)
  DBI::dbWriteTable(con, "ds_flowpaths", ds_fp)
  DBI::dbWriteTable(con, "us_flowpaths", us_fp)
  DBI::dbWriteTable(con, "site_id_col", data.frame(site_id_col = "site_id"))
  ihydro::as.ihydro(gp)
}

# `position = NULL` leaves the argument at its default.
.pdist_run <- function(position, pwise_all_links = TRUE, sampled = TRUE) {
  net <- .pdist_net(sampled)
  obj <- .pdist_gpkg(net)
  args <- list(obj, pwise_all_links = pwise_all_links)
  args$position <- position
  suppressMessages(do.call(ihydro::generate_pdist, args))
  con <- DBI::dbConnect(RSQLite::SQLite(), obj$outfile)
  on.exit(DBI::dbDisconnect(con))
  nm <- stats::setNames(net$name, net$link_id)
  rd <- function(tab) {
    x <- DBI::dbReadTable(con, tab)
    x$origin <- nm[as.character(x$origin)]
    x$destination <- nm[as.character(x$destination)]
    x
  }
  list(fcon = rd("fcon_pwise_dist"), funcon = rd("funcon_pwise_dist"))
}

.pd <- function(tab, o, d, col) {
  v <- tab[[col]][tab$origin == o & tab$destination == d]
  expect_length(v, 1)
  v
}

test_that("flow-connected distances run from point to point (outlet)", {
  r <- .pdist_run("outlet")
  fc <- r$fcon
  # each link with every link on its downstream path, itself included
  expect_equal(nrow(fc), 4 + 3 + 3 + 2 + 1 + 2) # A, X, B, J, K, D
  for (x in .pdist_net()$name) {
    expect_equal(.pd(fc, x, x, "directed_path_length"), 0)
  }
  expect_equal(.pd(fc, "X", "J", "directed_path_length"), 40) # len(J)
  expect_equal(.pd(fc, "A", "X", "directed_path_length"), 50)
  expect_equal(.pd(fc, "A", "J", "directed_path_length"), 50 + 40)
  expect_equal(.pd(fc, "A", "K", "directed_path_length"), 50 + 40 + 30)
  expect_equal(.pd(fc, "D", "K", "directed_path_length"), 30)
  expect_equal(fc$undirected_path_length, fc$directed_path_length)
})

test_that("flow-connected distances run from point to point (midpoint)", {
  r <- .pdist_run("midpoint")
  fc <- r$fcon
  for (x in .pdist_net()$name) {
    expect_equal(.pd(fc, x, x, "directed_path_length"), 0)
  }
  expect_equal(.pd(fc, "X", "J", "directed_path_length"), 25 + 20)
  expect_equal(.pd(fc, "A", "J", "directed_path_length"), 50 + 50 + 20)
  expect_equal(.pd(fc, "A", "K", "directed_path_length"), 50 + 50 + 40 + 15)
  expect_equal(fc$undirected_path_length, fc$directed_path_length)
})

test_that("flow-unconnected distances stop at the confluence (outlet)", {
  fu <- .pdist_run("outlet")$funcon
  # unordered unconnected pairs: A-B, X-B, A-D, X-D, B-D, J-D, both ways
  expect_equal(nrow(fu), 12)
  expect_equal(.pd(fu, "X", "B", "undirected_path_length"), 0)
  expect_equal(.pd(fu, "A", "B", "undirected_path_length"), 50) # len(X)
  expect_equal(.pd(fu, "J", "D", "undirected_path_length"), 0)
  expect_equal(.pd(fu, "A", "D", "undirected_path_length"), 50 + 40)
  expect_equal(.pd(fu, "B", "D", "undirected_path_length"), 40)
  expect_true(all(fu$directed_path_length == 0))
  expect_true(all(fu$prop_shared_catchment == 0))
  expect_true(all(fu$prop_shared_logcatchment == 0))
})

test_that("flow-unconnected distances stop at the confluence (midpoint)", {
  fu <- .pdist_run("midpoint")$funcon
  expect_equal(.pd(fu, "X", "B", "undirected_path_length"), 25 + 35)
  expect_equal(.pd(fu, "A", "B", "undirected_path_length"), 50 + 50 + 35)
  expect_equal(.pd(fu, "J", "D", "undirected_path_length"), 20 + 10)
  expect_equal(.pd(fu, "A", "D", "undirected_path_length"), 50 + 50 + 40 + 10)
  expect_equal(.pd(fu, "X", "D", "undirected_path_length"), 25 + 40 + 10)
})

test_that("flow-unconnected distances are symmetric", {
  for (position in c("outlet", "midpoint")) {
    fu <- .pdist_run(position)$funcon
    rev <- merge(
      fu,
      fu,
      by.x = c("origin", "destination"),
      by.y = c("destination", "origin")
    )
    expect_equal(nrow(rev), nrow(fu))
    expect_equal(rev$undirected_path_length.x, rev$undirected_path_length.y)
  }
})

test_that("site_outlet measures sampled links from their outlet", {
  # A, B, D (decimal ids) from their outlets; X, J, K from their midpoints
  r <- .pdist_run("site_outlet")
  fc <- r$fcon
  fu <- r$funcon
  for (x in .pdist_net()$name) {
    expect_equal(.pd(fc, x, x, "directed_path_length"), 0)
  }
  expect_equal(.pd(fc, "A", "X", "directed_path_length"), 25)
  expect_equal(.pd(fc, "A", "J", "directed_path_length"), 50 + 20)
  expect_equal(.pd(fc, "A", "K", "directed_path_length"), 50 + 40 + 15)
  expect_equal(.pd(fc, "X", "J", "directed_path_length"), 25 + 20)
  expect_equal(.pd(fc, "D", "K", "directed_path_length"), 15)
  expect_equal(.pd(fu, "A", "B", "undirected_path_length"), 50)
  expect_equal(.pd(fu, "X", "B", "undirected_path_length"), 25)
  expect_equal(.pd(fu, "J", "D", "undirected_path_length"), 20)
  expect_equal(.pd(fu, "A", "D", "undirected_path_length"), 50 + 40)
  expect_equal(.pd(fu, "B", "D", "undirected_path_length"), 40)
})

test_that("site_outlet is the default, and midpoint without sampling points", {
  expect_equal(.pdist_run(NULL), .pdist_run("site_outlet"))
  expect_equal(
    .pdist_run("site_outlet", sampled = FALSE),
    .pdist_run("midpoint", sampled = FALSE)
  )
  expect_error(.pdist_run("top"))
})

test_that("shared catchment proportions do not depend on the distances", {
  fc <- .pdist_run("outlet")$fcon
  # catchment areas: A 10, X 15, B 8, J 27, K 32, D 2
  expect_equal(.pd(fc, "A", "A", "prop_shared_catchment"), 1)
  expect_equal(.pd(fc, "A", "J", "prop_shared_catchment"), 10 / 27)
  expect_equal(.pd(fc, "B", "K", "prop_shared_logcatchment"), log(8) / log(32))
})

test_that("sampled links only give the matching subset of all links", {
  all <- .pdist_run("midpoint")
  sites <- .pdist_run("midpoint", pwise_all_links = FALSE)
  expect_setequal(unique(sites$fcon$origin), c("A", "B", "D"))
  m <- merge(sites$fcon, all$fcon, by = c("origin", "destination"))
  expect_equal(nrow(m), nrow(sites$fcon))
  expect_equal(m$directed_path_length.x, m$directed_path_length.y)
  m <- merge(sites$funcon, all$funcon, by = c("origin", "destination"))
  expect_equal(nrow(m), 6)
  expect_equal(m$undirected_path_length.x, m$undirected_path_length.y)
})
