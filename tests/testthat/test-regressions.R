library(testthat)

skip_on_cran()

# Regression tests for the issues documented in IHYDRO_ISSUES.md (2026-11-27).
# A small network is built once per file from the example DEM, with all-NA
# edge rows/columns added so the NA-margin case (issue 2) is always exercised.

.reg_env <- new.env()

.tool_opts <- function() {
  opts <- options()
  list(
    terra_tmp = terra::terraOptions(print = FALSE)$tempdir,
    wbt = whitebox::wbt_options(),
    # raw options too: wbt_options() shows an unset option as "", but
    # setting it to "" changes behaviour (wbt_verbose() becomes TRUE)
    wbt_raw = opts[grepl("^whitebox\\.", names(opts))],
    wbt_verbose = whitebox::wbt_verbose()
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

test_that("get_catchment() works with colour output on", {
  # The worker SQL used to be the printed show_query(), which dbplyr
  # highlights with ANSI codes when colour is on: "cannot open layer".
  fx <- .reg_fixture()
  future::plan(future::sequential)
  fp <- tempfile(fileext = ".gpkg")
  file.copy(fx$hy$outfile, fp)
  on.exit(unlink(fp), add = TRUE)
  # compute afresh rather than read catchments cached by earlier tests
  if ("Catchment_poly" %in% ihydro::ihydro_layers(ihydro::as_ihydro(fp))$layer_name) {
    sf::st_delete(fp, layer = "Catchment_poly", quiet = TRUE)
  }
  old <- options(cli.num_colors = 256)
  on.exit(options(old), add = TRUE)

  cp <- ihydro::get_catchment(ihydro::as_ihydro(fp), link_id = fx$links)
  expect_setequal(as.character(cp$link_id), fx$links)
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
  real_fun <- ihydro:::.catchment_worker

  old_opt <- options(ihydro.catchment_batch_size = 10L)
  on.exit(options(old_opt), add = TRUE)
  local_mocked_bindings(
    .catchment_worker = function(link_id, db_loc, p) {
      if (identical(link_id, fail_on)) stop("simulated crash")
      real_fun(link_id, db_loc, p)
    }
  )
  expect_error(ihydro::get_catchment(hy2, link_id = fx$links, return = FALSE))
  done <- ihydro:::.cached_catchment_ids(db, ihydro::ihydro_layers(hy2))
  expect_setequal(done, ord[1:20])

  # resume without the crash: no duplicates, same polygons as a single run
  local_mocked_bindings(.catchment_worker = real_fun)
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

# ── Helpers for the outlet-weight and attribute checks below ────────────────

.upstream_cells <- function(fx, lk, dem) {
  subb <- ihydro::read_ihydro(fx$hy, "Subbasins_poly")
  usf <- ihydro::read_ihydro(fx$hy, "us_flowpaths")
  sb <- subb[subb$link_id %in% usf$origin_link_id[usf$pour_point_id == lk], ]
  terra::rasterize(terra::vect(sb), dem, field = 1)
}

.multi_subbasin_links <- function(fx, n = 3, min_sub = 3) {
  usf <- ihydro::read_ihydro(fx$hy, "us_flowpaths")
  n_sub <- table(as.character(usf$pour_point_id))
  ids <- fx$links[fx$links %in% names(n_sub)[n_sub >= min_sub]]
  utils::head(ids, n)
}

test_that("columns of the sampling points keep names longer than 10 characters", {
  # the point layers used to be written through a shapefile, which cut
  # `station_identifier` to `sttn_dn` in them, but not in `site_id_col`
  fx <- .reg_fixture()
  future::plan(future::sequential)
  network <- file.path(fx$wd, "long_names.gpkg")
  unlink(network)
  file.copy(fx$hy$outfile, network)
  dem <- terra::rast(network, "dem_d8")
  sites <- sf::st_transform(sf::st_as_sf(ihydro::ex_data("sites_nc.shp")), sf::st_crs(dem))
  sites <- sites[seq_len(8), ]
  sites$station_identifier <- paste0("S", seq_len(nrow(sites)))
  sites$a_rather_long_measurement <- seq_len(nrow(sites)) / 4
  hy <- ihydro::generate_vectors(
    ihydro::as_ihydro(network),
    points = sites[, c("station_identifier", "a_rather_long_measurement")],
    site_id_col = "station_identifier",
    snap_distance = Inf,
    break_on_noSnap = FALSE,
    verbose = FALSE
  )
  snapped <- ihydro::read_ihydro(hy, "snapped_points")
  original <- ihydro::read_ihydro(hy, "original_points")
  expect_setequal(snapped$station_identifier, sites$station_identifier)
  expect_setequal(
    names(sf::st_drop_geometry(original)),
    c("station_identifier", "a_rather_long_measurement")
  )
  expect_equal(
    original$a_rather_long_measurement[match(sites$station_identifier, original$station_identifier)],
    sites$a_rather_long_measurement
  )
  links <- ihydro::read_ihydro(hy, "stream_links_attr")
  expect_setequal(stats::na.omit(links$station_identifier), sites$station_identifier)
})

test_that("fasttrib_points() takes the weights as a path or as an ihydro object", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- .multi_subbasin_links(fx, n = 2)
  weight_path <- file.path(fx$wd, "w_as_path.gpkg")
  unlink(weight_path)
  weights <- ihydro::prep_weights(fx$hy, weight_path, link_id = ids, weighting_scheme = c("iFLS", "iFLO"))
  attributes_with <- function(idw, schemes) {
    ihydro::fasttrib_points(
      input = fx$hy,
      loi_file = fx$loi_gp,
      iDW_file = idw,
      link_id = ids,
      weighting_scheme = schemes,
      loi_numeric_stats = "mean",
      verbose = FALSE
    )
  }
  all_schemes <- c("lumped", "iFLS", "iFLO")
  expect_identical(attributes_with(weight_path, all_schemes), attributes_with(weights, all_schemes))
  expect_identical(attributes_with(weight_path, "lumped"), attributes_with(weights, "lumped"))
  expect_error(attributes_with(file.path(fx$wd, "no_such_weights.gpkg"), all_schemes))
})

# ── Issues 8, 10: distance-weighted statistics over all catchment cells ─────

test_that("distance-weighted means and SDs equal the statistics over all catchment cells", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- .multi_subbasin_links(fx)
  expect_gt(length(ids), 0)
  wf <- file.path(fx$wd, "w_issue8.gpkg")
  unlink(wf)
  w <- ihydro::prep_weights(fx$hy, wf, link_id = ids, weighting_scheme = c("iFLS", "iFLO", "HAiFLO"))
  out <- ihydro::fasttrib_points(
    input = fx$hy,
    loi_file = fx$loi_gp,
    iDW_file = w,
    link_id = ids,
    weighting_scheme = c("iFLS", "iFLO", "HAiFLO"),
    loi_numeric_stats = c("mean", "sd"),
    temp_dir = file.path(fx$wd, "tmp_issue8"),
    verbose = FALSE
  )
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  lc <- terra::rast(fx$loi_gp, "lc")
  uc <- ihydro::read_ihydro(fx$hy, "unnest_catchment")
  for (lk in ids) {
    roi <- .upstream_cells(fx, lk, dem)
    x <- terra::values(terra::mask(lc, roi), mat = FALSE)
    g <- uc$unn_group[uc$link_id == lk]
    for (s in c("iFLS", "iFLO", "HAiFLO")) {
      wr <- if (s == "iFLS") {
        ihydro::read_ihydro(w, s)
      } else {
        terra::rast(w$outfile, paste0(s, "_unn_group", g))
      }
      wv <- terra::values(terra::mask(wr, roi), mat = FALSE)
      ok <- !is.na(x) & !is.na(wv)
      W <- sum(wv[ok])
      mu <- sum(wv[ok] * x[ok]) / W
      M <- sum(wv[ok] > 0)
      sd_hw <- sqrt(sum(wv[ok] * (x[ok] - mu)^2) / (W * (M - 1) / M))
      got <- out[out$link_id == lk, ]
      expect_equal(got[[paste0("lc_", s, "_mean")]], mu, tolerance = 1e-8, info = paste(lk, s))
      expect_equal(got[[paste0("lc_", s, "_sd")]], sd_hw, tolerance = 1e-8, info = paste(lk, s))
    }
  }
})

test_that("a layer that is constant in a catchment has SD and variance 0, not NA", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  const_fp <- file.path(fx$wd, "const.tif")
  const <- terra::classify(dem, cbind(-Inf, Inf, 5))
  names(const) <- "const"
  terra::writeRaster(const, const_fp, overwrite = TRUE)
  loi_gp <- file.path(fx$wd, "loi_const.gpkg")
  unlink(loi_gp)
  ihydro::process_loi(
    input = fx$hy,
    num_inputs = list(const = const_fp),
    output_filename = loi_gp,
    return_products = FALSE,
    verbose = FALSE
  )
  ids <- .multi_subbasin_links(fx)
  out <- ihydro::fasttrib_points(
    input = fx$hy,
    loi_file = loi_gp,
    link_id = ids,
    weighting_scheme = c("lumped", "iFLS"),
    loi_numeric_stats = c("mean", "sd", "variance"),
    temp_dir = file.path(fx$wd, "tmp_const"),
    verbose = FALSE
  )
  for (col in c("const_lumped_sd", "const_lumped_variance", "const_iFLS_sd", "const_iFLS_variance")) {
    expect_equal(out[[col]], rep(0, length(ids)), info = col)
  }
  expect_equal(out$const_iFLS_mean, rep(5, length(ids)), tolerance = 1e-12)
})

# ── Issues 12, 14: outlet weights ───────────────────────────────────────────

test_that("outlet weights are 1 at the outlet, never above 1, and HAiFLO = iFLO * (accum + 1)", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- .multi_subbasin_links(fx)
  wf <- file.path(fx$wd, "w_issue14.gpkg")
  unlink(wf)
  w <- ihydro::prep_weights(fx$hy, wf, link_id = ids, weighting_scheme = c("iFLO", "HAiFLO"))
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  acc <- terra::values(ihydro::read_ihydro(fx$hy, "dem_accum_d8"), mat = FALSE)
  pts <- ihydro::read_ihydro(fx$hy, "stream_links")
  uc <- ihydro::read_ihydro(fx$hy, "unnest_catchment")
  for (lk in ids) {
    g <- uc$unn_group[uc$link_id == lk]
    iflo <- terra::values(terra::rast(w$outfile, paste0("iFLO_unn_group", g)), mat = FALSE)
    ha <- terra::values(terra::rast(w$outfile, paste0("HAiFLO_unn_group", g)), mat = FALSE)
    cell <- terra::cellFromXY(dem, sf::st_coordinates(pts[pts$link_id == lk, ]))
    expect_equal(iflo[cell], 1, tolerance = 1e-6, info = lk)
    expect_true(is.na(ha[cell]), info = lk)
    expect_lte(max(iflo, na.rm = TRUE), 1 + 1e-6)
    roi <- !is.na(terra::values(.upstream_cells(fx, lk, dem), mat = FALSE))
    expect_false(anyNA(iflo[roi]), info = lk) # every catchment cell has a weight
    k <- roi & !is.na(ha)
    expect_equal(ha[k], iflo[k] * (acc[k] + 1), tolerance = 1e-6, info = lk)
  }
})

test_that("prep_weights(return_products = TRUE) returns every scheme", {
  # It looked for layers named "iFLO" and "HAiFLO", but outlet weights are
  # stored per unnested group (iFLO_unn_group<id>): "Layer not found".
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- .multi_subbasin_links(fx)
  wf <- file.path(fx$wd, "w_return.gpkg")
  unlink(wf)
  schemes <- c("iFLS", "HAiFLS", "iFLO", "HAiFLO")
  w <- ihydro::prep_weights(fx$hy, wf, link_id = ids, weighting_scheme = schemes, return_products = TRUE)

  expect_s3_class(w, "ihydro")
  expect_true(all(schemes %in% names(w)))
  for (s in schemes) expect_s4_class(w[[s]], "SpatRaster")
  expect_equal(terra::nlyr(w$iFLS), 1)
  layers <- ihydro::ihydro_layers(w)$layer_name
  for (s in c("iFLO", "HAiFLO")) {
    groups <- grep(paste0("^", s, "_unn_group"), layers, value = TRUE)
    expect_gt(length(groups), 0)
    expect_setequal(names(w[[s]]), groups)
  }
})

test_that("prep_weights() computes outlet weights only for the requested targets", {
  # It used to compute every catchment of each target's unnested group.
  fx <- .reg_fixture()
  future::plan(future::sequential)
  uc <- ihydro::read_ihydro(fx$hy, "unnest_catchment")
  uc <- uc[as.character(uc$link_id) %in% fx$links, ]
  g <- names(which(table(uc$unn_group) >= 2))[1]
  skip_if(is.na(g), "no unnested group with two catchments")
  pair <- utils::head(as.character(uc$link_id[uc$unn_group == g]), 2)

  wf <- file.path(fx$wd, "w_only_targets.gpkg")
  unlink(wf)
  w <- ihydro::prep_weights(fx$hy, wf, link_id = pair[1], weighting_scheme = "iFLO")

  expect_identical(as.character(ihydro::read_ihydro(w, "weight_targets")$link_id), pair[1])
  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  iflo <- terra::values(terra::rast(wf, paste0("iFLO_unn_group", g)), mat = FALSE)
  catchment <- terra::values(.upstream_cells(fx, pair[1], dem), mat = FALSE)
  expect_identical(!is.na(iflo), !is.na(catchment)) # the target's catchment only

  # a target of the same group that was not requested: an error, not NA weights
  expect_error(
    ihydro::fasttrib_points(fx$hy, loi_file = fx$loi_gp, iDW_file = w, link_id = pair[2], weighting_scheme = "iFLO"),
    "no iFLO/HAiFLO weights"
  )
  out <- ihydro::fasttrib_points(fx$hy, loi_file = fx$loi_gp, iDW_file = w, link_id = pair[1], weighting_scheme = "iFLO")
  expect_identical(as.character(out$link_id), pair[1])
})

test_that(".write_raster_gpkg() tags cells as areas, without moving them", {
  # GDAL's GeoPackage default (grid-value-is-center) tags rasters
  # AREA_OR_POINT=Point, for which WhiteboxTools writes vector coordinates on
  # the cell corners.
  r <- terra::rast(nrows = 3, ncols = 4, xmin = 0, xmax = 120, ymin = 0, ymax = 90, crs = "EPSG:32617")
  terra::values(r) <- as.numeric(1:12)
  names(r) <- "x"
  f <- tempfile(fileext = ".gpkg")
  on.exit(unlink(f), add = TRUE)
  ihydro:::.write_raster_gpkg(r, f)

  expect_true(any(grepl("AREA_OR_POINT=Area", terra::describe(f))))
  back <- terra::rast(f)
  expect_equal(as.vector(terra::ext(back)), as.vector(terra::ext(r)))
  expect_equal(terra::values(back, mat = FALSE), as.numeric(1:12))
})

test_that(".lines_to_cell_centres() moves wbt lines onto the stream cells", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 120, ymin = 0, ymax = 120, crs = "EPSG:32617")
  terra::values(r) <- NA
  cells <- c(2, 6, 10, 11) # a stream down the second column, then east
  r[cells] <- 1
  centres <- terra::xyFromCell(r, cells)
  ln <- function(xy) sf::st_sf(id = 1, geometry = sf::st_sfc(sf::st_linestring(xy), crs = 32617))

  # half a cell right and down, as WhiteboxTools 2.4.0 writes them
  shifted <- ihydro:::.lines_to_cell_centres(ln(sweep(centres, 2, c(15, -15), "+")), r)
  expect_equal(unname(sf::st_coordinates(shifted)[, 1:2]), unname(centres))
  expect_identical(sf::st_crs(shifted), sf::st_crs(32617))

  # lines already on the centres are not moved
  same <- ihydro:::.lines_to_cell_centres(ln(centres), r)
  expect_equal(unname(sf::st_coordinates(same)[, 1:2]), unname(centres))

  # the shift is half a cell on each axis, whatever the resolution
  r2 <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 240, ymin = 0, ymax = 120, crs = "EPSG:32617")
  terra::values(r2) <- NA
  r2[cells] <- 1
  centres2 <- terra::xyFromCell(r2, cells)
  shifted2 <- ihydro:::.lines_to_cell_centres(ln(sweep(centres2, 2, c(30, -15), "+")), r2)
  expect_equal(unname(sf::st_coordinates(shifted2)[, 1:2]), unname(centres2))
})

test_that(".run_rolling() hands over every value, in order", {
  future::plan(future::sequential)
  got <- c()
  ihydro:::.run_rolling(
    lapply(1:5, function(i) list(i = i)),
    fun = function(i) i^2,
    n_workers = 2,
    on_value = function(v) got <<- c(got, v),
    packages = character(0)
  )
  expect_identical(got, (1:5)^2)
})

# ── Issue 13: exact catchment polygons ──────────────────────────────────────

test_that("catchments are the exact union of their subbasins, one MULTIPOLYGON per link", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  cp <- ihydro::get_catchment(fx$hy, link_id = fx$links)
  expect_false(anyDuplicated(as.character(cp$link_id)) > 0)
  expect_true(all(as.character(sf::st_geometry_type(cp)) == "MULTIPOLYGON"))
  expect_identical(ihydro:::.gpkg_geom_type(fx$hy$outfile, "Catchment_poly"), "MULTIPOLYGON")
  expect_true(all(sf::st_is_valid(cp)))

  dem <- ihydro::read_ihydro(fx$hy, "dem_final")
  for (lk in utils::head(fx$links, 15)) {
    ref <- which(!is.na(terra::values(.upstream_cells(fx, lk, dem), mat = FALSE)))
    cov <- exactextractr::exact_extract(
      dem,
      cp[cp$link_id == lk, ],
      include_cell = TRUE,
      progress = FALSE
    )[[1]]
    # every touched cell is fully covered (no slivers) and is an upstream cell
    expect_gt(min(cov$coverage_fraction), 0.999)
    expect_setequal(cov$cell, ref)
  }
})

test_that("an old POLYGON catchment cache is rebuilt", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- utils::head(fx$links, 3)
  cp <- ihydro::get_catchment(fx$hy, link_id = ids)
  db <- file.path(fx$wd, "old_cache.gpkg")
  file.copy(fx$hy$outfile, db, overwrite = TRUE)
  sf::st_delete(db, layer = "Catchment_poly", quiet = TRUE)
  sf::write_sf(suppressWarnings(sf::st_cast(cp, "POLYGON")), db, layer = "Catchment_poly")
  expect_identical(ihydro:::.gpkg_geom_type(db, "Catchment_poly"), "POLYGON")

  expect_message(
    cp2 <- ihydro::get_catchment(ihydro::as_ihydro(db), link_id = ids),
    "Rebuilding"
  )
  expect_identical(ihydro:::.gpkg_geom_type(db, "Catchment_poly"), "MULTIPOLYGON")
  expect_equal(nrow(cp2), length(ids))
})

# ── Issue 6: link_id indexes ────────────────────────────────────────────────

test_that("link_id is indexed on the polygon and link layers", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ihydro::get_catchment(fx$hy, link_id = utils::head(fx$links, 2), return = FALSE)
  con <- DBI::dbConnect(RSQLite::SQLite(), fx$hy$outfile)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  idx <- DBI::dbGetQuery(con, "SELECT name FROM sqlite_master WHERE type = 'index'")$name
  expect_true(all(
    c("Subbasins_poly_link_id", "Catchment_poly_link_id", "stream_links_link_id") %in% idx
  ))
})

# ── Edit E: temporary folders ───────────────────────────────────────────────

test_that("ihydro removes the temporary folders it creates, and only those", {
  fx <- .reg_fixture()
  future::plan(future::sequential)
  ids <- utils::head(fx$links, 2)

  # a temp_dir passed in is kept
  user_dir <- file.path(fx$wd, "user_tmp")
  dir.create(user_dir, showWarnings = FALSE)
  wf <- file.path(fx$wd, "w_tmp1.gpkg")
  unlink(wf)
  ihydro::prep_weights(fx$hy, wf, link_id = ids, weighting_scheme = "iFLS", temp_dir = user_dir)
  expect_true(dir.exists(user_dir))

  # a temp_dir the call creates is removed ...
  new_dir <- file.path(fx$wd, "new_tmp")
  unlink(new_dir, recursive = TRUE)
  wf <- file.path(fx$wd, "w_tmp2.gpkg")
  unlink(wf)
  ihydro::prep_weights(fx$hy, wf, link_id = ids, weighting_scheme = "iFLS", temp_dir = new_dir)
  expect_false(dir.exists(new_dir))

  # ... also when the call fails
  err_dir <- file.path(fx$wd, "err_tmp")
  unlink(err_dir, recursive = TRUE)
  expect_error(ihydro::fasttrib_points(
    input = fx$hy,
    loi_file = fx$loi_gp,
    loi_cols = "no_such_layer",
    link_id = ids,
    weighting_scheme = "lumped",
    temp_dir = err_dir
  ))
  expect_false(dir.exists(err_dir))
})

# ── Tables have declared column types ───────────────────────────────────────

test_that("every column of every table has a declared type", {
  # Tables created from a query (CREATE TABLE ... AS SELECT) had computed
  # columns with no type, and GDAL reported "Field format '' not supported"
  # whenever it listed the layers of the GeoPackage (sf::st_layers(), QGIS).
  fx <- .site_network_fixture()
  gpkg <- fx$hydro$outfile
  ihydro::get_catchment(fx$hydro, link_id = "1", return = FALSE)

  con <- DBI::dbConnect(RSQLite::SQLite(), gpkg)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  tables <- DBI::dbListTables(con)
  tables <- tables[!grepl("^(gpkg_|rtree_|sqlite_)", tables)]
  expect_true(all(
    c("ds_flowpaths", "us_flowpaths", "fcon_pwise_dist", "funcon_pwise_dist") %in% tables
  ))
  for (table in tables) {
    columns <- DBI::dbGetQuery(con, sprintf("PRAGMA table_info('%s')", table))
    expect_identical(columns$name[columns$type == ""], character(), label = table)
  }
  types <- function(table) {
    columns <- DBI::dbGetQuery(con, sprintf("PRAGMA table_info('%s')", table))
    stats::setNames(columns$type, columns$name)
  }
  expect_identical(
    types("us_flowpaths"),
    c(pour_point_id = "TEXT", origin_link_id = "TEXT")
  )
  expect_identical(
    types("fcon_pwise_dist"),
    c(
      origin = "TEXT",
      destination = "TEXT",
      directed_path_length = "REAL",
      prop_shared_catchment = "REAL",
      prop_shared_logcatchment = "REAL",
      undirected_path_length = "REAL"
    )
  )
  expect_setequal(names(types("funcon_pwise_dist")), names(types("fcon_pwise_dist")))
  expect_true(all(types("funcon_pwise_dist")[-(1:2)] == "REAL"))

  # the tables are indexed as before
  indexes <- DBI::dbGetQuery(
    con,
    "SELECT name FROM sqlite_master WHERE type = 'index'"
  )$name
  expect_true(all(
    c(
      "us_flowpaths_pour_point_id",
      "us_flowpaths_origin_link_id",
      "fcon_pwise_dist_origin",
      "fcon_pwise_dist_destination",
      "funcon_pwise_dist_origin",
      "funcon_pwise_dist_destination"
    ) %in% indexes
  ))

  # GDAL lists the layers without a warning
  expect_no_warning(sf::st_layers(gpkg))
})
