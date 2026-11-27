library(testthat)

skip_on_cran()

# Regression tests for the issues documented in IHYDRO_ISSUES.md (2026-11-27).
# A small network is built once per file from the example DEM, with all-NA
# edge rows/columns added so the NA-margin case (issue 2) is always exercised.

.reg_env <- new.env()

.tool_opts <- function() {
  list(
    terra_tmp = terra::terraOptions(print = FALSE)$tempdir,
    wbt = whitebox::wbt_options()
  )
}

.reg_fixture <- function() {
  if (!is.null(.reg_env$fx)) {
    return(.reg_env$fx)
  }
  skip_if_not_installed("whitebox")

  wd <- file.path(tempdir(), "ihydro_regressions")
  unlink(wd, recursive = TRUE)
  dir.create(wd, recursive = TRUE)

  dem <- ihydro::ex_data("elev_ned_30m.tif")
  dem[1:6, ] <- NA
  dem[, (terra::ncol(dem) - 3):terra::ncol(dem)] <- NA
  dem_fp <- file.path(wd, "dem_na.tif")
  terra::writeRaster(dem, dem_fp, overwrite = TRUE)

  lc <- ihydro::ex_data("landuse_r.tif")
  names(lc) <- "lc"
  lc_fp <- file.path(wd, "lc.tif")
  terra::writeRaster(lc, lc_fp, overwrite = TRUE)

  opts_before <- .tool_opts()

  hydro_tmp <- file.path(wd, "tmp_hydro")
  dir.create(hydro_tmp)
  hy <- ihydro::process_hydrology(
    dem = dem_fp,
    threshold = 1000L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 5,
    depression_corr = "breach",
    return_products = FALSE,
    output_filename = file.path(wd, "hydro.gpkg"),
    temp_dir = hydro_tmp,
    verbose = FALSE
  )
  opts_after_hydro <- .tool_opts()

  loi_tmp <- file.path(wd, "tmp_loi")
  dir.create(loi_tmp)
  loi_gp <- file.path(wd, "loi.gpkg")
  ihydro::process_loi(
    input = hy,
    num_inputs = list(lc = lc_fp),
    cat_inputs = list(lcc = lc_fp),
    output_filename = loi_gp,
    temp_dir = loi_tmp,
    return_products = FALSE,
    verbose = FALSE
  )
  opts_after_loi <- .tool_opts()

  links <- ihydro::read_ihydro(hy, "stream_links_attr")
  links <- as.character(links$link_id[links$link_lngth > 0])

  .reg_env$fx <- list(
    wd = wd,
    hy = hy,
    loi_gp = loi_gp,
    links = links,
    hydro_tmp = hydro_tmp,
    loi_tmp = loi_tmp,
    opts_before = opts_before,
    opts_after_hydro = opts_after_hydro,
    opts_after_loi = opts_after_loi
  )
  .reg_env$fx
}

# ── Issue 3: terra / whitebox options are restored ──────────────────────────

test_that("process_hydrology() and process_loi() restore terra and whitebox options", {
  fx <- .reg_fixture()
  expect_identical(fx$opts_after_hydro, fx$opts_before)
  expect_identical(fx$opts_after_loi, fx$opts_before)
})

test_that("terra still works after an ihydro temp_dir is deleted", {
  fx <- .reg_fixture()
  unlink(c(fx$hydro_tmp, fx$loi_tmp), recursive = TRUE)
  old <- terra::terraOptions(print = FALSE)$todisk
  on.exit(terra::terraOptions(todisk = old), add = TRUE)
  terra::terraOptions(todisk = TRUE)
  expect_no_error(terra::rast(nrows = 20, ncols = 20, vals = 1) + 1)
})

test_that("tool options are restored when a function errors", {
  before <- .tool_opts()
  td <- file.path(tempdir(), basename(tempfile()))
  dir.create(td)
  f <- function() {
    old <- ihydro:::.snapshot_tool_options()
    on.exit(ihydro:::.restore_tool_options(old), add = TRUE)
    whitebox::wbt_options(wd = td, verbose = FALSE)
    terra::terraOptions(tempdir = td)
    stop("boom")
  }
  expect_error(f(), "boom")
  expect_identical(.tool_opts(), before)
  unlink(td, recursive = TRUE)
})

# ── Issue 2: LOI layers are on the DEM grid ─────────────────────────────────

test_that("process_loi() writes layers on the DEM grid when the DEM has NA margins", {
  fx <- .reg_fixture()
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  loi <- terra::rast(fx$loi_gp, "lc")
  expect_true(terra::compareGeom(loi, dem, stopOnError = FALSE, messages = FALSE))
})

test_that(".align_loi_to_dem() repairs extent-only mismatches and rejects others", {
  fx <- .reg_fixture()
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  loi <- terra::rast(fx$loi_gp, "lc")

  # unchanged when already aligned
  expect_identical(
    ihydro:::.align_loi_to_dem(fx$loi_gp, dem, tempdir()),
    fx$loi_gp
  )

  # LOI written by older versions: cropped to the DEM's data bounding box
  small <- terra::crop(loi, terra::ext(dem) - terra::res(dem)[1] * 5)
  small_fp <- file.path(fx$wd, "loi_small.tif")
  terra::writeRaster(small, small_fp, overwrite = TRUE)
  fixed_fp <- ihydro:::.align_loi_to_dem(small_fp, dem, tempdir())
  fixed <- terra::rast(fixed_fp)
  expect_true(terra::compareGeom(fixed, dem, stopOnError = FALSE, messages = FALSE))
  expect_identical(names(fixed), names(loi))
  inner <- terra::ext(small)
  expect_equal(
    terra::values(terra::crop(fixed, inner)),
    terra::values(terra::crop(loi, inner))
  )

  # different resolution: abort with a clear message
  coarse_fp <- file.path(fx$wd, "loi_coarse.tif")
  terra::writeRaster(terra::aggregate(loi, 2), coarse_fp, overwrite = TRUE)
  expect_error(
    ihydro:::.align_loi_to_dem(coarse_fp, dem, tempdir()),
    "not on the grid"
  )
})

# ── Issue 5: get_catchment() caching, ordering, incremental writes ──────────

test_that("get_catchment() computes, caches and returns catchments in target order", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  cp <- ihydro::get_catchment(fx$hy, link_id = fx$links)
  expect_s3_class(cp, "sf")
  expect_setequal(as.character(cp$link_id), fx$links)
  expect_identical(
    unique(as.character(cp$link_id)),
    fx$links[fx$links %in% cp$link_id]
  )
  cached <- ihydro:::.cached_catchment_ids(
    fx$hy$outfile,
    ihydro::ihydro_layers(fx$hy)
  )
  expect_setequal(cached, fx$links)

  # a second call reads from the cache and adds no rows
  n_rows <- nrow(ihydro::read_ihydro(fx$hy, "Catchment_poly"))
  cp2 <- ihydro::get_catchment(fx$hy, link_id = fx$links)
  expect_identical(nrow(ihydro::read_ihydro(fx$hy, "Catchment_poly")), n_rows)
  expect_equal(nrow(cp2), nrow(cp))
})

test_that(".order_by_catchment_cost() puts the largest catchments first", {
  fx <- .reg_fixture()
  ord <- ihydro:::.order_by_catchment_cost(fx$hy$outfile, fx$links)
  expect_setequal(ord, fx$links)
  usf <- ihydro::read_ihydro(fx$hy, "us_flowpaths")
  n <- table(as.character(usf$pour_point_id))[ord]
  n[is.na(n)] <- 0
  expect_false(is.unsorted(rev(as.numeric(n))))
})

test_that(".balance_bins() keeps every link once and balances cost", {
  cost <- c(100, 60, 50, 40, 30, 20, 10, 5, 1, 0)
  ids <- as.character(seq_along(cost))
  bins <- ihydro:::.balance_bins(ids, cost, n_bins = 3)
  expect_length(bins, 3)
  expect_setequal(unlist(bins), ids)
  expect_false(anyDuplicated(unlist(bins)) > 0)
  loads <- sapply(bins, function(b) sum(pmax(cost[match(b, ids)], 1)))
  # LPT bound: max load <= mean load + largest single job
  expect_lte(max(loads), mean(loads) + max(cost))
  # never more bins than links
  expect_length(ihydro:::.balance_bins(ids[1:2], cost[1:2], n_bins = 8), 2)
})

test_that("get_catchment() writes finished batches so an interrupted run resumes", {
  fx <- .reg_fixture()
  future::plan(future::sequential)

  ihydro::get_catchment(fx$hy, link_id = fx$links, return = FALSE) # reference

  # fresh copy of the database with an empty Catchment_poly
  db <- file.path(fx$wd, "resume.gpkg")
  file.copy(fx$hy$outfile, db, overwrite = TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(), db)
  DBI::dbExecute(con, "DELETE FROM Catchment_poly")
  DBI::dbDisconnect(con)
  hy2 <- ihydro::as_ihydro(db)

  ord <- ihydro:::.order_by_catchment_cost(db, fx$links)
  fail_on <- ord[25] # third batch of 10
  real_fun <- ihydro:::compute_single_catchment

  old_opt <- options(ihydro.catchment_batch_size = 10L)
  on.exit(options(old_opt), add = TRUE)
  local_mocked_bindings(
    compute_single_catchment = function(link_id, db_loc, p) {
      if (identical(link_id, fail_on)) stop("simulated crash")
      real_fun(link_id, db_loc, p)
    }
  )
  expect_error(ihydro::get_catchment(hy2, link_id = fx$links, return = FALSE))
  done <- ihydro:::.cached_catchment_ids(db, ihydro::ihydro_layers(hy2))
  expect_setequal(done, ord[1:20])

  # resume without the crash: no duplicates, same polygons as a single run
  local_mocked_bindings(compute_single_catchment = real_fun)
  res <- ihydro::get_catchment(hy2, link_id = fx$links)
  all_rows <- ihydro::read_ihydro(hy2, "Catchment_poly")
  ref <- ihydro::read_ihydro(fx$hy, "Catchment_poly")
  expect_setequal(as.character(all_rows$link_id), fx$links)
  # same number of polygon rows per link as an uninterrupted run (no re-appends)
  expect_equal(
    as.vector(table(as.character(all_rows$link_id))[fx$links]),
    as.vector(table(as.character(ref$link_id))[fx$links])
  )
  area_of <- function(x) {
    a <- tapply(as.numeric(sf::st_area(x)), as.character(x$link_id), sum)
    as.vector(a[fx$links])
  }
  expect_equal(area_of(all_rows), area_of(ref), tolerance = 1e-8)
})

# ── Issue 1: lumped medians attached to the right links ─────────────────────

test_that("lumped medians match exact_extract() by link_id when tasks hold several links", {
  fx <- .reg_fixture()
  future::plan(future::sequential)

  cp <- ihydro::get_catchment(fx$hy, link_id = fx$links)
  loi <- terra::rast(fx$loi_gp, "lc")
  truth <- tibble::tibble(
    link_id = as.character(cp$link_id),
    expected = exactextractr::exact_extract(loi, cp, "median", progress = FALSE)
  )

  for (nb in c(1L, 3L, 7L)) {
    out <- ihydro::fasttrib_points(
      input = fx$hy,
      out_filename = file.path(fx$wd, paste0("lump_", nb, ".csv")),
      loi_file = fx$loi_gp,
      link_id = fx$links,
      weighting_scheme = "lumped",
      loi_numeric_stats = c("mean", "median"),
      n_batches = nb,
      temp_dir = file.path(fx$wd, paste0("tmp_ft_", nb)),
      verbose = FALSE
    )
    got <- tibble::tibble(
      link_id = as.character(out$link_id),
      got = out$lc_lumped_median
    )
    m <- dplyr::inner_join(truth, got, by = "link_id")
    expect_equal(nrow(m), length(fx$links), info = paste("n_batches =", nb))
    expect_equal(m$got, m$expected, tolerance = 1e-6, info = paste("n_batches =", nb))
  }
})

test_that(".quantile_label() gives unambiguous labels", {
  expect_identical(
    ihydro:::.quantile_label(c(0, 0.025, 0.25, 0.5, 0.99, 0.999, 1)),
    c("q0", "q2.5", "q25", "q50", "q99", "q99.9", "q100")
  )
})

test_that("lumped quantiles are returned and match exact_extract() by link_id", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  cp <- ihydro::get_catchment(fx$hy, link_id = fx$links)
  loi <- terra::rast(fx$loi_gp, "lc")
  qs <- c(0.75, 0.025, 0.25) # unsorted on purpose
  ee <- exactextractr::exact_extract(
    loi, cp, "quantile", quantiles = sort(qs),
    progress = FALSE, force_df = TRUE
  )
  names(ee) <- c("e2.5", "e25", "e75")
  ee$link_id <- as.character(cp$link_id)

  for (st in list("mean", c("mean", "median"))) {
    out <- ihydro::fasttrib_points(
      input = fx$hy,
      out_filename = file.path(fx$wd, paste0("quant_", length(st), ".csv")),
      loi_file = fx$loi_gp,
      link_id = fx$links,
      weighting_scheme = "lumped",
      loi_numeric_stats = st,
      quantiles = qs,
      n_batches = 3,
      temp_dir = file.path(fx$wd, paste0("tmp_quant_", length(st))),
      verbose = FALSE
    )
    q_cols <- c("lc_lumped_q2.5", "lc_lumped_q25", "lc_lumped_q75")
    expect_true(all(q_cols %in% names(out)), info = paste(st, collapse = ","))
    expect_identical("lc_lumped_median" %in% names(out), "median" %in% st)

    m <- merge(
      as.data.frame(out)[, c("link_id", q_cols)],
      ee,
      by = "link_id"
    )
    expect_equal(nrow(m), length(fx$links))
    expect_equal(m$lc_lumped_q2.5, m$e2.5, tolerance = 1e-6)
    expect_equal(m$lc_lumped_q25, m$e25, tolerance = 1e-6)
    expect_equal(m$lc_lumped_q75, m$e75, tolerance = 1e-6)
  }
})

test_that("variance is returned, and categorical layers only get proportions", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  meta <- sf::read_sf(fx$loi_gp, "loi_meta")
  cat_vars <- meta$loi_var_nms[meta$loi_type == "cat_rast"]
  expect_gt(length(cat_vars), 1)

  opts_before <- .tool_opts()
  out <- ihydro::fasttrib_points(
    input = fx$hy,
    out_filename = file.path(fx$wd, "cat_var.csv"),
    loi_file = fx$loi_gp,
    link_id = fx$links[1:8],
    weighting_scheme = c("lumped", "iFLS"),
    loi_numeric_stats = c("mean", "sd", "variance", "median", "min", "max", "sum"),
    quantiles = c(0.25, 0.75),
    temp_dir = file.path(fx$wd, "tmp_cat_var"),
    verbose = FALSE
  )
  expect_identical(.tool_opts(), opts_before) # issue 3, for fasttrib_points()

  # "variance" used to be silently dropped (the code checked for "var")
  for (ws in c("lumped", "iFLS")) {
    v <- out[[paste0("lc_", ws, "_variance")]]
    s <- out[[paste0("lc_", ws, "_sd")]]
    expect_false(is.null(v), info = ws)
    expect_equal(v, s^2, tolerance = 1e-8, info = ws)
  }

  # categorical layers: exactly one *_prop column per class and scheme
  cat_cols <- names(out)[Reduce(`|`, lapply(paste0(cat_vars, "_"), startsWith, x = names(out)))]
  expect_setequal(
    cat_cols,
    as.vector(outer(cat_vars, c("lumped", "iFLS"), paste, sep = "_")) |> paste0("_prop")
  )

  # lumped proportions equal the share of catchment cells in each class
  cp <- ihydro::get_catchment(fx$hy, link_id = fx$links[1:8])
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  lcc <- terra::rast(fx$loi_gp, cat_vars)
  direct <- t(sapply(seq_len(nrow(cp)), function(i) {
    m <- terra::rasterize(terra::vect(cp[i, ]), dem)
    colSums(terra::values(terra::mask(lcc, m)), na.rm = TRUE) /
      sum(!is.na(terra::values(m)))
  }))
  got <- as.data.frame(out)[
    match(as.character(cp$link_id), as.character(out$link_id)),
    paste0(cat_vars, "_lumped_prop")
  ]
  expect_equal(unname(as.matrix(got)), unname(direct), tolerance = 1e-8)
})

test_that("lumped statistics do not depend on which other weighting schemes are requested", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- fx$links[1:8]
  stats <- c("mean", "sd", "min", "max", "sum")
  run <- function(ws, tag) {
    out <- ihydro::fasttrib_points(
      input = fx$hy,
      out_filename = file.path(fx$wd, paste0("ws_", tag, ".csv")),
      loi_file = fx$loi_gp,
      link_id = ids,
      weighting_scheme = ws,
      loi_numeric_stats = stats,
      temp_dir = file.path(fx$wd, paste0("tmp_ws_", tag)),
      verbose = FALSE
    )
    out <- out[order(as.character(out$link_id)), ]
    as.data.frame(out[, c("link_id", paste0("lc_lumped_", stats))])
  }
  # lumped only with iDW_file = NULL used to error / return no lumped columns
  lump_only <- run("lumped", "l")
  with_s <- run(c("lumped", "iFLS"), "ls")
  with_o <- run(c("lumped", "iFLO"), "lo")
  expect_equal(nrow(lump_only), length(ids))
  expect_false(anyNA(lump_only$lc_lumped_mean))
  expect_equal(lump_only, with_s, ignore_attr = TRUE)
  expect_equal(with_o, with_s, ignore_attr = TRUE)
})
