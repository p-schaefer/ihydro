# Tests for trimming DEM streams to burn lines (process_flowdir(stream_keep_thresh))
# and the gaps it can cut into the network (IHYDRO_ISSUES.md, issues 15-17),
# plus the mem_fraction bounds of fasttrib_points() (issue 16).

# ── Fast unit tests ──────────────────────────────────────────────────────────

test_that(".d8_next_cell follows the whitebox D8 pointer", {
  # 3 x 3 grid, centre cell 5; terra numbers cells row by row
  ptr <- c(1, 2, 4, 8, 16, 32, 64, 128)
  expect_equal(
    ihydro:::.d8_next_cell(rep(5, 8), ptr, 3, 3),
    c(3, 6, 9, 8, 7, 4, 1, 2) # NE, E, SE, S, SW, W, NW, N
  )
  # no flow, NA pointer, and flow off the grid
  expect_equal(
    ihydro:::.d8_next_cell(c(5, 5, 3, 7), c(0, NA, 1, 16), 3, 3),
    c(NA_real_, NA, NA, NA)
  )
})

test_that(".d8_fill_downstream closes gaps and drops cells off the network", {
  # One row of 6 cells flowing east; all are streams. Kept: 1-2 and 5, plus
  # an off-network cell in a second row.
  r <- terra::rast(nrows = 2, ncols = 6, xmin = 0, xmax = 6, ymin = 0, ymax = 2)
  d8 <- terra::setValues(r, c(rep(2, 5), 0, rep(0, 6)))
  streams <- terra::setValues(r, c(rep(1, 6), rep(NA, 6)))
  kept <- terra::setValues(r, c(1, 1, NA, NA, 1, NA, NA, NA, 1, NA, NA, NA))

  out <- ihydro:::.d8_fill_downstream(kept, streams, d8)
  v <- terra::values(out$rast, mat = FALSE)
  expect_equal(which(!is.na(v) & v > 0), 1:6) # gap 3-4 and cell 6 added
  expect_equal(out$n_added, 3L)
  expect_equal(out$n_dropped, 1L)
  # the input raster is not modified
  expect_equal(sum(!is.na(terra::values(kept))), 4L)
})

test_that(".burn_overlap equals the overlap with the union of the burn buffers", {
  crs <- 32617
  ln <- function(...) sf::st_linestring(rbind(...))
  burn <- sf::st_sfc(
    ln(c(0, 0), c(1000, 0)),
    ln(c(0, 10), c(1000, 10)), # overlaps the first buffer
    ln(c(500, -500), c(500, 500)), # crosses both
    crs = crs
  )
  dem <- sf::st_sfc(
    ln(c(100, 5), c(350, 5)), # inside both overlapping buffers
    ln(c(450, 0), c(550, 0)), # at the crossing
    ln(c(0, 30), c(250, 30)), # partly inside (buffer half-width 25)
    ln(c(0, 200), c(250, 200)), # touches nothing
    crs = crs
  )
  burn_buf <- sf::st_buffer(burn, 25, endCapStyle = "FLAT")
  dem_buf <- sf::st_buffer(dem, 10, endCapStyle = "FLAT")

  u <- sf::st_union(burn_buf)
  expected <- vapply(
    seq_along(dem_buf),
    function(i) {
      x <- sf::st_intersection(dem_buf[i], u)
      if (length(x) == 0L) {
        return(NA_real_)
      }
      as.numeric(sf::st_area(x) / sf::st_area(dem_buf[i]))
    },
    numeric(1)
  )

  got <- ihydro:::.burn_overlap(dem_buf, burn_buf, n_workers = 1)
  expect_equal(got, expected, tolerance = 1e-9)
  expect_true(is.na(got[4]))
  expect_equal(got[1:2], c(1, 1), tolerance = 1e-9)
  # split into several tasks (run sequentially without a plan): same result
  expect_equal(ihydro:::.burn_overlap(dem_buf, burn_buf, n_workers = 3), got)

  # and on fresh multisession workers, where sf is not loaded yet
  skip_on_cran()
  old_plan <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(old_plan), add = TRUE)
  expect_equal(ihydro:::.burn_overlap(dem_buf, burn_buf, n_workers = 2), got)
})

test_that("fasttrib_points() accepts mem_fraction at its bounds (issue 16)", {
  gp <- tempfile(fileext = ".gpkg")
  file.create(gp)
  on.exit(unlink(gp))
  fake <- ihydro::as.ihydro(gp)

  mem_err <- function(m) {
    msg <- tryCatch(
      {
        suppressWarnings(ihydro::fasttrib_points(fake, mem_fraction = m))
        ""
      },
      error = function(e) conditionMessage(e)
    )
    grepl("mem_fraction", msg, fixed = TRUE)
  }
  expect_false(mem_err(0.1))
  expect_false(mem_err(0.9))
  expect_true(mem_err(0.09))
  expect_true(mem_err(0.91))
  expect_true(mem_err(NA_real_))
  expect_true(mem_err(c(0.2, 0.3)))
})

# ── Regression: gaps in a trimmed network (issue 17) ─────────────────────────
#
# With stream_keep_thresh = 0.5 the example data has links that end without a
# downstream link although their D8 flow path reaches another link. Their
# area was missing from the catchments of the links below.

.gap_env <- new.env()

.gap_fixture <- function() {
  if (!is.null(.gap_env$fx)) {
    return(.gap_env$fx)
  }
  skip_on_cran()
  skip_if_not_installed("whitebox")

  wd <- file.path(tempdir(), "ihydro_stream_gaps")
  unlink(wd, recursive = TRUE)
  dir.create(wd, recursive = TRUE)

  flowdir <- function(fill, name) {
    ihydro::process_flowdir(
      dem = ihydro::ex_data("elev_ned_30m.tif"),
      burn_streams = ihydro::ex_data("streams.shp"),
      burn_depth = 5,
      threshold = 100L,
      stream_keep_thresh = 0.5,
      stream_keep_fill = fill,
      depression_corr = "breach",
      output_filename = file.path(wd, name),
      temp_dir = file.path(wd, paste0("tmp_", name))
    )
  }
  trimmed <- flowdir(FALSE, "none.gpkg")
  filled <- flowdir(TRUE, "fill.gpkg")
  file.copy(trimmed$outfile, file.path(wd, "reconnect.gpkg"))
  reconnect <- ihydro::as.ihydro(file.path(wd, "reconnect.gpkg"))

  vectors <- function(x, reconnect_gaps) {
    w <- character()
    x <- withCallingHandlers(
      ihydro::generate_vectors(x, reconnect_gaps = reconnect_gaps),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }
    )
    x <- ihydro::trace_flowpaths(x)
    list(x = x, warnings = w)
  }

  .gap_env$fx <- list(
    none = vectors(trimmed, FALSE),
    fill = vectors(filled, FALSE),
    reconnect = vectors(reconnect, TRUE)
  )
  .gap_env$fx
}

# Links that end at a gap, recomputed from the written outputs
.gaps_in <- function(x) {
  links <- ihydro::read_ihydro(x, "stream_links")
  attr <- ihydro::read_ihydro(x, "stream_links_attr")
  pts <- ihydro::read_ihydro(x, "stream_points")
  pts_attr <- ihydro::read_ihydro(x, "stream_points_attr")
  links <- merge(links, attr[, c("link_id", "trib_id", "dslink_id1")], by = "link_id")
  pts <- merge(pts, pts_attr[, c("ID", "link_id", "trib_id")], by = "ID")
  ihydro:::.find_stream_gaps(
    links,
    pts,
    d8 = ihydro::read_ihydro(x, "dem_d8"),
    streams = ihydro::read_ihydro(x, "dem_streams_d8_sub")
  )
}

# Share of each link's D8 catchment missing from its network catchment (the
# union of its upstream subbasins)
.missing_share <- function(x) {
  links <- ihydro::read_ihydro(x, "stream_links")
  attr <- ihydro::read_ihydro(x, "stream_links_attr")
  us <- ihydro::read_ihydro(x, "us_flowpaths")
  acc <- ihydro::read_ihydro(x, "dem_accum_d8")
  d8_area <- terra::extract(acc, terra::vect(links))[, 2] * prod(terra::res(acc))
  us$a <- as.numeric(attr$sbbsn_area)[match(us$origin_link_id, attr$link_id)]
  net <- tapply(us$a, us$pour_point_id, sum)
  net_area <- as.numeric(net[as.character(links$link_id)])
  pmax(0, 1 - net_area / d8_area)
}

test_that("without a repair, gaps are reported and catchments miss area", {
  fx <- .gap_fixture()
  expect_true(any(grepl("no downstream link", fx$none$warnings)))
  expect_gt(nrow(.gaps_in(fx$none$x)), 0)
  expect_gt(sum(.missing_share(fx$none$x) > 0.5, na.rm = TRUE), 0)
})

test_that("stream_keep_fill leaves no gaps and complete catchments", {
  fx <- .gap_fixture()
  expect_false(any(grepl("no downstream link", fx$fill$warnings)))
  expect_equal(nrow(.gaps_in(fx$fill$x)), 0L)
  expect_true(all(.missing_share(fx$fill$x) <= 0.01, na.rm = TRUE))

  # still a subset of the untrimmed streams, and a superset of the trimmed
  full <- terra::values(ihydro::read_ihydro(fx$fill$x, "dem_streams_d8"), mat = FALSE)
  sub_fill <- terra::values(ihydro::read_ihydro(fx$fill$x, "dem_streams_d8_sub"), mat = FALSE)
  sub_none <- terra::values(ihydro::read_ihydro(fx$none$x, "dem_streams_d8_sub"), mat = FALSE)
  on <- function(v) !is.na(v) & v > 0
  expect_true(all(on(full)[on(sub_fill)]))
  expect_true(all(on(sub_fill)[on(sub_none)]))
  expect_gt(sum(on(sub_fill)), sum(on(sub_none)))
})

test_that("reconnect_gaps links every gap to the link below it", {
  fx <- .gap_fixture()
  gaps <- .gaps_in(fx$none$x)
  x <- fx$reconnect$x
  attr <- ihydro::read_ihydro(x, "stream_links_attr")
  us <- ihydro::read_ihydro(x, "us_flowpaths")

  expect_false(any(grepl("no downstream link", fx$reconnect$warnings)))
  expect_equal(nrow(.gaps_in(x)), 0L)
  # same stream network as without the repair
  expect_equal(nrow(attr), nrow(ihydro::read_ihydro(fx$none$x, "stream_links_attr")))

  i <- match(gaps$link_id, attr$link_id)
  expect_equal(as.numeric(attr$dslink_id1[i]), as.numeric(gaps$ds_link_id))
  expect_equal(as.numeric(attr$dstrib_id1[i]), as.numeric(gaps$ds_trib_id))
  # the link above each gap is in the catchment of the link below it
  for (g in seq_len(nrow(gaps))) {
    expect_true(
      as.character(gaps$link_id[g]) %in%
        us$origin_link_id[us$pour_point_id == as.character(gaps$ds_link_id[g])]
    )
  }
  miss_none <- .missing_share(fx$none$x)
  miss_rec <- .missing_share(x)
  expect_equal(sum(miss_rec > 0.5, na.rm = TRUE), 0L)
  expect_lt(sum(miss_rec > 0.01, na.rm = TRUE), sum(miss_none > 0.01, na.rm = TRUE))
})
