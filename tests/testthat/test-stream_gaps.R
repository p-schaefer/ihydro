# Tests for trimming DEM streams to burn lines (process_flowdir(stream_keep_thresh))
# and the virtual streams that keep the trimmed network connected
# (IHYDRO_ISSUES.md, issues 15-17),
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
  expect_setequal(out$added, c(3, 4, 6))
  expect_equal(out$n_dropped, 1L)
  # the input raster is not modified
  expect_equal(sum(!is.na(terra::values(kept))), 4L)
})

test_that(".keep_stream_pieces trims each link from its upstream end", {
  keep <- function(overlap, thresh = 0.5) {
    ihydro:::.keep_stream_pieces(rep(1, length(overlap)), seq_along(overlap), overlap, thresh)
  }
  # the first piece above the threshold, and everything below it
  expect_equal(keep(c(0.1, 0.9, 0.2, 0.8)), c(FALSE, TRUE, TRUE, TRUE))
  # no piece above the threshold: the link is dropped, even where it touches
  # the burn buffers (these pieces used to be kept)
  expect_equal(keep(c(0.1, 0.3, 0.5)), c(FALSE, FALSE, FALSE))
  # pieces that touch no burn buffer (NA) count as 0: they do not shift the
  # position of the first kept piece, and are kept below it
  expect_equal(keep(c(NA, 0.1, 0.9)), c(FALSE, FALSE, TRUE))
  expect_equal(keep(c(0.9, NA, 0.1)), c(TRUE, TRUE, TRUE))
  expect_equal(keep(c(NA, NA)), c(FALSE, FALSE))

  # several links, pieces in any order
  link <- c(2, 1, 2, 1, 3, 2)
  piece <- c(3, 1, 1, 2, 1, 2)
  overlap <- c(0.0, 0.9, 0.2, 0.0, 0.4, 0.7)
  expect_equal(
    ihydro:::.keep_stream_pieces(link, piece, overlap, 0.5),
    c(TRUE, TRUE, FALSE, TRUE, FALSE, TRUE)
  )
})

test_that("virtual stream cells give each link its virtual length and line", {
  # One row of 5 cells flowing east, then south-east off the row; 30 x 20 m
  # cells. Link 1: cells 1-3 (3 virtual), link 2: cells 4-5 (both virtual).
  r <- terra::rast(nrows = 2, ncols = 6, xmin = 0, xmax = 180, ymin = 0, ymax = 40, crs = "EPSG:32617")
  d8 <- terra::setValues(r, c(2, 2, 2, 2, 4, 0, rep(0, 6)))
  virtual <- terra::setValues(r, c(NA, NA, 1, 1, 1, NA, rep(NA, 6)))
  pts <- sf::st_as_sf(
    data.frame(link_id = c(1, 1, 1, 2, 2), terra::xyFromCell(r, 1:5)),
    coords = c("x", "y"),
    crs = 32617
  )

  expect_equal(ihydro:::.d8_step_length(c(2, 8, 4, 0, NA), c(30, 20)), c(30, 20, sqrt(1300), 0, 0))

  pts <- ihydro:::.flag_virtual_points(pts, virtual)
  expect_equal(pts$virtual, c(0L, 0L, 1L, 1L, 1L))
  expect_equal(ihydro:::.flag_virtual_points(pts, NULL)$virtual, rep(0L, 5))

  out <- ihydro:::.virtual_stream_attrs(pts, d8)
  expect_equal(out$final_points$virt_lngth, c(30, 30, 30, 30 + sqrt(1300), 30 + sqrt(1300)))
  expect_equal(out$lines$link_id, c(1, 2))
  expect_equal(as.numeric(sf::st_length(out$lines)), out$lines$virt_lngth)
  # the line of a link starts on its first virtual cell and ends on the cell
  # its last virtual cell drains to
  expect_equal(
    unname(sf::st_coordinates(out$lines[1, ])[, 1:2]),
    unname(terra::xyFromCell(r, 3:4))
  )

  # no virtual cells: zero lengths, no lines
  none <- ihydro:::.virtual_stream_attrs(ihydro:::.flag_virtual_points(pts, NULL), d8)
  expect_equal(none$final_points$virt_lngth, rep(0, 5))
  expect_null(none$lines)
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
# With stream_keep_thresh = 0.5 the example data has stretches that are
# trimmed away below kept ones. The kept part above used to end without a
# downstream link, and its area was missing from the catchments of the links
# below. process_flowdir() now bridges them with virtual streams.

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

  build <- function(name, ...) {
    # stream_keep_thresh is deprecated, and warns
    x <- suppressWarnings(ihydro::process_flowdir(
      dem = ihydro::ex_data("elev_ned_30m.tif"),
      burn_streams = ihydro::ex_data("streams.shp"),
      burn_depth = 5,
      threshold = 100L,
      depression_corr = "breach",
      output_filename = file.path(wd, name),
      temp_dir = file.path(wd, paste0("tmp_", name)),
      ...
    ))
    w <- character()
    x <- withCallingHandlers(
      ihydro::generate_vectors(
        x,
        points = ihydro::ex_data("sites_nc.shp"),
        site_id_col = "site_id",
        snap_distance = 250,
        break_on_noSnap = FALSE
      ),
      warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
      }
    )
    x <- ihydro::trace_flowpaths(x)
    list(x = x, warnings = w)
  }

  .gap_env$fx <- list(
    trimmed = build("trimmed.gpkg", stream_keep_thresh = 0.5),
    untrimmed = build("untrimmed.gpkg")
  )
  .gap_env$fx
}

# Links that end at a gap, recomputed from the written outputs
.gaps_in <- function(x, streams = ihydro::read_ihydro(x, "dem_streams_d8_sub")) {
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
    streams = streams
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

.on <- function(r) {
  v <- terra::values(r, mat = FALSE)
  !is.na(v) & v > 0
}

test_that("a trimmed network is connected by virtual streams", {
  fx <- .gap_fixture()
  x <- fx$trimmed$x

  full <- .on(ihydro::read_ihydro(x, "dem_streams_d8"))
  sub <- .on(ihydro::read_ihydro(x, "dem_streams_d8_sub"))
  virtual <- .on(ihydro::read_ihydro(x, "dem_streams_d8_virtual"))

  # trimming removes streams; virtual cells are streams of the DEM network
  expect_lt(sum(sub), sum(full))
  expect_true(all(full[sub]))
  expect_gt(sum(virtual), 0)
  expect_true(all(sub[virtual]))

  # every stream cell drains to a stream cell, or off the grid: no stretch
  # ends above another one
  d8 <- ihydro::read_ihydro(x, "dem_d8")
  cells <- which(sub)
  nxt <- ihydro:::.d8_next_cell(cells, terra::extract(d8, cells)[, 1], terra::nrow(d8), terra::ncol(d8))
  expect_true(all(sub[nxt[!is.na(nxt)]]))

  # no gaps, no warning about them, and complete catchments
  expect_false(any(grepl("no downstream link", fx$trimmed$warnings)))
  expect_equal(nrow(.gaps_in(x)), 0L)
  expect_true(all(.missing_share(x) <= 0.01, na.rm = TRUE))
})

test_that("each link of the DEM network is kept from one of its cells down to its end", {
  fx <- .gap_fixture()
  x <- fx$trimmed$x

  # the cells of the DEM network, with the link each belongs to before
  # trimming (links split at sampling points have decimals)
  cells <- merge(
    ihydro::read_ihydro(fx$untrimmed$x, "stream_points"),
    ihydro::read_ihydro(fx$untrimmed$x, "stream_points_attr")[, c("ID", "link_id", "USChnLn_Fr")],
    by = "ID"
  )
  link <- floor(as.numeric(cells$link_id))
  sub <- ihydro::read_ihydro(x, "dem_streams_d8_sub")
  virtual <- ihydro::read_ihydro(x, "dem_streams_d8_virtual")
  at <- terra::vect(cells)
  kept <- !is.na(terra::extract(sub, at)[, 2]) & is.na(terra::extract(virtual, at)[, 2])

  # going down a link (USChnLn_Fr grows downstream), the cells are dropped up
  # to a point and kept from there on: never kept, then dropped again
  downstream <- order(link, cells$USChnLn_Fr)
  kept_to_the_end <- tapply(kept[downstream], link[downstream], function(k) !is.unsorted(k))
  expect_true(all(kept_to_the_end))

  # some links are kept whole, some in part, some not at all
  share_kept <- tapply(kept, link, mean)
  expect_gt(sum(share_kept == 1), 0)
  expect_gt(sum(share_kept == 0), 0)
  expect_gt(sum(share_kept > 0 & share_kept < 1), 0)
})

test_that("virtual streams are flagged in the outputs of generate_vectors()", {
  fx <- .gap_fixture()
  x <- fx$trimmed$x

  pts <- merge(
    ihydro::read_ihydro(x, "stream_points"),
    ihydro::read_ihydro(x, "stream_points_attr"),
    by = "ID"
  )
  virtual <- ihydro::read_ihydro(x, "dem_streams_d8_virtual")
  on_virtual <- terra::extract(virtual, terra::vect(pts))[, 2]
  expect_equal(pts$virtual == 1, !is.na(on_virtual))
  expect_equal(sum(pts$virtual), sum(.on(virtual)))

  attr <- ihydro::read_ihydro(x, "stream_links_attr")
  expect_false("virtual" %in% names(attr))
  expect_true(all(attr$virt_lngth >= 0))
  expect_true(all(attr$virt_lngth <= attr$link_lngth + 1e-6))
  expect_gt(sum(attr$virt_lngth > 0), 0)
  # links with virtual cells are those with a virtual length (a virtual cell
  # that drains off the grid has no length)
  with_cells <- unique(as.character(pts$link_id[pts$virtual == 1]))
  expect_true(all(as.character(attr$link_id[attr$virt_lngth > 0]) %in% with_cells))

  lines <- ihydro::read_ihydro(x, "stream_lines_virtual")
  expect_setequal(as.character(lines$link_id), as.character(attr$link_id[attr$virt_lngth > 0]))
  i <- match(as.character(lines$link_id), as.character(attr$link_id))
  expect_equal(as.numeric(sf::st_length(lines)), attr$virt_lngth[i], tolerance = 1e-6)
  expect_equal(lines$virt_lngth, attr$virt_lngth[i], tolerance = 1e-6)
  # the virtual lines run along the stream lines
  all_lines <- sf::st_union(ihydro::read_ihydro(x, "stream_lines"))
  expect_true(all(sf::st_is_within_distance(lines, all_lines, dist = 1e-6, sparse = FALSE)))

  # sampling points are not snapped to virtual stream cells
  snapped <- ihydro::read_ihydro(x, "snapped_points")
  expect_gt(nrow(snapped), 0)
  expect_true(all(is.na(terra::extract(virtual, terra::vect(snapped))[, 2])))
})

test_that("without the virtual streams, the trimmed network has gaps", {
  # the kept streams alone (what dem_streams_d8_sub held before virtual
  # streams): links end above other links
  fx <- .gap_fixture()
  x <- fx$trimmed$x
  kept <- terra::mask(
    ihydro::read_ihydro(x, "dem_streams_d8_sub"),
    ihydro::read_ihydro(x, "dem_streams_d8_virtual"),
    inverse = TRUE
  )
  d8 <- ihydro::read_ihydro(x, "dem_d8")
  cells <- which(.on(kept))
  nxt <- ihydro:::.d8_next_cell(cells, terra::extract(d8, cells)[, 1], terra::nrow(d8), terra::ncol(d8))
  ends <- cells[!is.na(nxt) & !.on(kept)[nxt]]
  expect_gt(length(ends), 0)
  tr <- ihydro:::.d8_trace_to_stream(ends, d8, kept)
  expect_gt(sum(!is.na(tr$cell)), 0)
})

test_that("an untrimmed network has no virtual streams", {
  fx <- .gap_fixture()
  x <- fx$untrimmed$x
  layers <- ihydro::ihydro_layers(x)$layer_name
  expect_false("dem_streams_d8_virtual" %in% layers)
  expect_false("stream_lines_virtual" %in% layers)
  expect_true(all(ihydro::read_ihydro(x, "stream_points_attr")$virtual == 0))
  expect_true(all(ihydro::read_ihydro(x, "stream_links_attr")$virt_lngth == 0))
  expect_equal(nrow(.gaps_in(x)), 0L)
})
