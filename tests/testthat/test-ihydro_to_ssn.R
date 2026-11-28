library(testthat)

skip_on_cran()

# ihydro_to_ssn() against the SSNbler workflow run step by step, as in the
# SSNbler introduction (https://pet221.github.io/SSNbler/articles/introduction.html):
#   lines_to_lsn() -> sites_to_lsn() (obs, preds) -> updist_edges() ->
#   updist_sites() -> afv_edges() -> afv_sites() -> ssn_assemble()
# ihydro_to_ssn() computes the edge upstream distances and AFVs before adding
# the sites; the results must be identical.

.ssn_env <- new.env()

.ssn_fixture <- function() {
  if (!is.null(.ssn_env$fx)) {
    return(.ssn_env$fx)
  }
  skip_if_not_installed("SSNbler")
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)

  wd <- file.path(tempdir(), "ihydro_ssn_test")
  unlink(wd, recursive = TRUE)
  dir.create(wd, recursive = TRUE)

  sites_fp <- file.path(wd, "sites.shp")
  terra::writeVector(ihydro::ex_data("sites_nc.shp"), sites_fp, overwrite = TRUE)

  hy <- suppressWarnings(ihydro::process_hydrology(
    dem = ihydro::ex_data("elev_ned_30m.tif"),
    threshold = 1000L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 5,
    depression_corr = "breach",
    points = sites_fp,
    site_id_col = "site_id",
    snap_distance = 250L,
    break_on_noSnap = FALSE,
    pwise_dist = FALSE,
    output_filename = file.path(wd, "hydro.gpkg"),
    return_products = FALSE,
    verbose = FALSE
  ))

  attr <- ihydro::read_ihydro(hy, "stream_links_attr")
  attr <- attr[attr$link_lngth > 0, ]
  resp <- sf::st_drop_geometry(sf::read_sf(sites_fp))
  resp$site_id <- as.character(resp$site_id)
  obs <- merge(
    data.frame(link_id = as.character(attr$link_id), site_id = as.character(attr$site_id)),
    resp[, c("site_id", "value")],
    by = "site_id"
  )
  pred <- data.frame(link_id = as.character(attr$link_id[is.na(attr$site_id)]))

  .ssn_env$fx <- list(wd = wd, hy = hy, obs = obs, pred = pred)
  .ssn_env$fx
}

# The SSNbler inputs, built here from the GeoPackage layers (not with ihydro's
# internal helpers): stream lines with the link attributes and upstream
# catchment area, and sites at their links' outlet points.
.ssnbler_inputs <- function(hy, obs, pred) {
  attr <- ihydro::read_ihydro(hy, "stream_links_attr")
  attr <- attr[attr$link_lngth > 0, ]
  attr$link_id <- as.character(attr$link_id)
  usf <- ihydro::read_ihydro(hy, "us_flowpaths")
  usf$sbbsn_area <- attr$sbbsn_area[match(usf$origin_link_id, attr$link_id)]
  area <- stats::aggregate(sbbsn_area ~ pour_point_id, usf, sum)
  attr$area <- area$sbbsn_area[match(attr$link_id, area$pour_point_id)]
  attr <- attr[, setdiff(names(attr), c("ID", "link_type", "link_class"))]

  lines <- ihydro::read_ihydro(hy, "stream_lines")
  lines$link_id <- as.character(lines$link_id)
  streams <- dplyr::left_join(lines, attr, by = "link_id")

  pts <- ihydro::read_ihydro(hy, "stream_links")
  pts$link_id <- as.character(pts$link_id)
  at_outlet <- function(x) dplyr::right_join(pts, x, by = "link_id")

  list(streams = streams, obs = at_outlet(obs), pred = at_outlet(pred))
}

.res <- function(hy) terra::res(ihydro::read_ihydro(hy, "dem_final"))[[1]]

.drop_geom <- function(x) {
  x <- sf::st_drop_geometry(x)
  x <- as.data.frame(x)
  x[, setdiff(names(x), "netgeom"), drop = FALSE]
}

test_that("ihydro_to_ssn() equals the SSNbler workflow run step by step", {
  fx <- .ssn_fixture()
  future::plan(future::sequential)
  tol <- sqrt(.res(fx$hy)) / 8

  # ── ihydro ────────────────────────────────────────────────────────────────
  ih <- ihydro::ihydro_to_ssn(
    fx$hy,
    obs = fx$obs,
    pred = fx$pred,
    lsn_path = file.path(fx$wd, "lsn_ihydro"),
    verbose = FALSE
  )

  # ── SSNbler, as in its introduction ───────────────────────────────────────
  inp <- .ssnbler_inputs(fx$hy, fx$obs, fx$pred)
  lsn <- file.path(fx$wd, "lsn_ssnbler")
  unlink(lsn, recursive = TRUE)
  edges <- SSNbler::lines_to_lsn(
    streams = inp$streams,
    lsn_path = lsn,
    check_topology = TRUE,
    snap_tolerance = tol,
    topo_tolerance = tol,
    overwrite = TRUE,
    verbose = FALSE
  )
  # same inputs only if ihydro's topology repair was not needed
  expect_false(file.exists(file.path(lsn, "node_errors.gpkg")))

  obs <- SSNbler::sites_to_lsn(
    sites = inp$obs, edges = edges, lsn_path = lsn, file_name = "obs",
    snap_tolerance = Inf, save_local = TRUE, overwrite = TRUE, verbose = FALSE
  )
  preds <- SSNbler::sites_to_lsn(
    sites = inp$pred, edges = edges, lsn_path = lsn, file_name = "pred",
    snap_tolerance = Inf, save_local = TRUE, overwrite = TRUE, verbose = FALSE
  )
  edges <- SSNbler::updist_edges(
    edges = edges, save_local = TRUE, lsn_path = lsn, calc_length = TRUE, verbose = FALSE
  )
  site_list <- SSNbler::updist_sites(
    sites = list(obs = obs, pred = preds), edges = edges,
    length_col = "Length", save_local = TRUE, lsn_path = lsn
  )
  edges <- SSNbler::afv_edges(
    edges = edges, infl_col = "area", segpi_col = "areaPI",
    afv_col = "afvArea", lsn_path = lsn
  )
  site_list <- SSNbler::afv_sites(
    sites = site_list, edges = edges, afv_col = "afvArea",
    save_local = TRUE, lsn_path = lsn
  )
  ref <- SSNbler::ssn_assemble(
    edges = edges, lsn_path = lsn, obs_sites = site_list$obs,
    preds_list = site_list["pred"], ssn_path = file.path(lsn, "ref.ssn"),
    import = TRUE, check = FALSE, afv_col = "afvArea", overwrite = TRUE,
    verbose = FALSE
  )

  # ── Compare ──────────────────────────────────────────────────────────────
  expect_s3_class(ih, "SSN")
  expect_true(SSNbler::ssn_check(ih, afv_col = "afvArea", verbose = FALSE))
  expect_true(SSNbler::ssn_check(ref, afv_col = "afvArea", verbose = FALSE))
  expect_identical(names(ih$preds), "pred")

  # edges: same lines, rids, lengths, upstream distances, AFVs and networks
  expect_equal(nrow(ih$edges), nrow(ref$edges))
  expect_setequal(names(ih$edges), names(ref$edges))
  e_ih <- .drop_geom(ih$edges)
  e_ref <- .drop_geom(ref$edges)[, names(e_ih)]
  expect_equal(e_ih, e_ref, tolerance = 1e-10, ignore_attr = TRUE)
  expect_true(all(sf::st_equals_exact(ih$edges, ref$edges, par = 1e-8, sparse = FALSE) |> diag()))
  expect_identical(ih$edges$netgeom, ref$edges$netgeom)
  for (col in c("Length", "upDist", "area", "areaPI", "afvArea")) {
    expect_false(anyNA(ih$edges[[col]]), info = col)
  }
  # the most downstream edge of each network has AFV 1
  outlet_afv <- tapply(ih$edges$afvArea, ih$edges$netID, max)
  expect_equal(as.numeric(outlet_afv), rep(1, length(outlet_afv)), tolerance = 1e-12)

  # sites: same snapping, upstream distances, AFVs and identifiers
  for (s in c("obs", "pred")) {
    a <- if (s == "obs") ih$obs else ih$preds$pred
    b <- if (s == "obs") ref$obs else ref$preds$pred
    expect_equal(nrow(a), nrow(b), info = s)
    expect_setequal(names(a), names(b))
    da <- .drop_geom(a)
    expect_equal(da, .drop_geom(b)[, names(da)], tolerance = 1e-10, ignore_attr = TRUE, info = s)
    expect_true(all(diag(sf::st_equals_exact(a, b, par = 1e-8, sparse = FALSE))), info = s)
    expect_identical(a$netgeom, b$netgeom, info = s)
  }
  expect_equal(nrow(ih$obs), nrow(fx$obs))
  expect_equal(nrow(ih$preds$pred), nrow(fx$pred))
  expect_setequal(ih$obs$link_id, fx$obs$link_id)
  # sites sit on their link
  expect_identical(
    as.character(ih$edges$link_id[match(ih$obs$rid, ih$edges$rid)]),
    as.character(ih$obs$link_id)
  )

  # ── Same SSN2 distances and model ─────────────────────────────────────────
  skip_if_not_installed("SSN2")
  SSN2::ssn_create_distmat(ih, predpts = "pred", overwrite = TRUE)
  SSN2::ssn_create_distmat(ref, predpts = "pred", overwrite = TRUE)
  fit <- function(x) {
    SSN2::ssn_lm(
      value ~ 1,
      ssn.object = x,
      tailup_type = "exponential",
      taildown_type = "none",
      euclid_type = "none",
      additive = "afvArea"
    )
  }
  m_ih <- fit(ih)
  m_ref <- fit(ref)
  expect_equal(coef(m_ih), coef(m_ref), tolerance = 1e-8)
  expect_equal(
    unlist(coef(m_ih, type = "ssn")),
    unlist(coef(m_ref, type = "ssn")),
    tolerance = 1e-6
  )
  expect_equal(
    predict(m_ih, newdata = "pred"),
    predict(m_ref, newdata = "pred"),
    tolerance = 1e-6
  )
})

test_that("ihydro_to_ssn() works with only observed or only prediction sites", {
  fx <- .ssn_fixture()
  future::plan(future::sequential)

  only_obs <- ihydro::ihydro_to_ssn(
    fx$hy, obs = fx$obs, lsn_path = file.path(fx$wd, "lsn_obs"), verbose = FALSE
  )
  expect_s3_class(only_obs, "SSN")
  expect_equal(nrow(only_obs$obs), nrow(fx$obs))
  expect_length(only_obs$preds, 0)

  only_pred <- ihydro::ihydro_to_ssn(
    fx$hy, pred = fx$pred, lsn_path = file.path(fx$wd, "lsn_pred"),
    ssn_path = file.path(fx$wd, "only_pred.ssn"), verbose = FALSE
  )
  expect_s3_class(only_pred, "SSN")
  expect_identical(names(only_pred$preds), "pred")
  expect_true(dir.exists(file.path(fx$wd, "only_pred.ssn")))
})

test_that("ihydro_to_ssn() rejects sites on unknown links", {
  fx <- .ssn_fixture()
  expect_error(
    ihydro::ihydro_to_ssn(fx$hy, obs = data.frame(link_id = "no_such_link", value = 1)),
    "not in the iHydro object"
  )
  expect_error(
    ihydro::ihydro_to_ssn(fx$hy, obs = data.frame(value = 1)),
    "link_id"
  )
})
