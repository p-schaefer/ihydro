library(testthat)

skip_on_cran()

# Compare ihydro with hydroweight (https://github.com/GLFC-WET/hydroweight)
# where the two overlap:
# - the inverse-distance weighting layers (iFLS, HAiFLS, iFLO, HAiFLO);
# - the catchment statistics computed from given weights
#   (hydroweight_attributes() vs fasttrib_points());
# - .process_input(), which ihydro adapted from hydroweight.
# hydroweight works one target at a time, so a few catchments are compared:
# the largest terminal link and the two largest non-terminal links.

.hw_env <- new.env()

.hw_fixture <- function() {
  if (!is.null(.hw_env$fx)) {
    return(.hw_env$fx)
  }
  skip_if_not_installed("hydroweight")
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)

  wd <- file.path(tempdir(), "ihydro_hw_compare")
  unlink(wd, recursive = TRUE)
  dir.create(wd, recursive = TRUE)

  hy <- ihydro::process_hydrology(
    dem = ihydro::ex_data("elev_ned_30m.tif"),
    threshold = 1000L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 5,
    depression_corr = "breach",
    return_products = FALSE,
    output_filename = file.path(wd, "hydro.gpkg"),
    verbose = FALSE
  )
  dem <- ihydro::read_ihydro(hy, "dem_final")

  dem_fp <- file.path(wd, "dem.tif")
  terra::writeRaster(dem, dem_fp, overwrite = TRUE)
  whitebox::wbt_slope(dem_fp, file.path(wd, "slope.tif"), verbose_mode = FALSE)
  lc <- ihydro::ex_data("landuse_r.tif")
  names(lc) <- "LC"
  terra::writeRaster(lc, file.path(wd, "LC.tif"), overwrite = TRUE)
  loi <- ihydro::process_loi(
    dem = dem,
    num_inputs = list(slope = file.path(wd, "slope.tif")),
    cat_inputs = list(landcover = file.path(wd, "LC.tif")),
    output_filename = file.path(wd, "loi.gpkg"),
    return_products = FALSE,
    verbose = FALSE
  )

  attr <- ihydro::read_ihydro(hy, "stream_links_attr")
  attr <- attr[attr$link_lngth > 0, ]
  attr <- attr[order(-attr$USChnLn_To), ]
  links <- as.character(c(
    attr$link_id[is.na(attr$dstrib_id1)][1],
    attr$link_id[!is.na(attr$dstrib_id1)][1:2]
  ))

  inv <- function(x) (x * 0.001 + 1)^-1
  w <- ihydro::prep_weights(
    hy,
    file.path(wd, "weights.gpkg"),
    link_id = links,
    inv_function = inv
  )

  acc <- ihydro::read_ihydro(hy, "dem_accum_d8")
  pts <- ihydro::read_ihydro(hy, "stream_links")
  subb <- ihydro::read_ihydro(hy, "Subbasins_poly")
  usfp <- ihydro::read_ihydro(hy, "us_flowpaths")
  uc <- ihydro::read_ihydro(hy, "unnest_catchment")

  hw_S <- suppressMessages(hydroweight::hydroweight(
    hydroweight_dir = wd,
    target_S = ihydro::read_ihydro(hy, "dem_streams_d8_sub"),
    target_uid = "S",
    OS_combine = FALSE,
    dem = dem,
    flow_accum = acc,
    weighting_scheme = c("lumped", "iFLS", "HAiFLS"),
    inv_function = inv,
    save_output = FALSE,
    wrap_return_products = FALSE
  ))

  per_link <- lapply(stats::setNames(links, links), function(lk) {
    sb <- subb[subb$link_id %in% usfp$origin_link_id[usfp$pour_point_id == lk], ]
    roi <- terra::rasterize(terra::vect(sb), dem, field = 1)
    names(roi) <- "roi"
    hw_O <- suppressMessages(hydroweight::hydroweight(
      hydroweight_dir = wd,
      target_O = pts[pts$link_id == lk, ],
      target_uid = paste0("O", lk),
      OS_combine = FALSE,
      dem = dem,
      flow_accum = acc,
      weighting_scheme = c("iFLO", "HAiFLO"),
      inv_function = inv,
      save_output = FALSE,
      wrap_return_products = FALSE
    ))
    g <- uc$unn_group[uc$link_id == lk]
    ih_O <- lapply(c(iFLO = "iFLO", HAiFLO = "HAiFLO"), function(s) {
      r <- terra::rast(w$outfile, paste0(s, "_unn_group", g))
      names(r) <- s
      r
    })
    list(roi = roi, hw_O = hw_O, ih_O = ih_O, outlet = pts[pts$link_id == lk, ])
  })

  .hw_env$fx <- list(
    wd = wd, hy = hy, loi = loi, w = w, links = links, dem = dem,
    hw_S = hw_S, per_link = per_link
  )
  .hw_env$fx
}

.vals <- function(r) terra::values(r, mat = FALSE)

# ── Weighting layers ─────────────────────────────────────────────────────────

test_that("iFLS and HAiFLS equal hydroweight's over the whole DEM", {
  fx <- .hw_fixture()
  for (s in c("iFLS", "HAiFLS")) {
    a <- .vals(ihydro::read_ihydro(fx$w, s))
    b <- .vals(fx$hw_S[[s]])
    expect_identical(is.na(a), is.na(b), label = paste(s, "NA pattern"))
    expect_equal(a, b, tolerance = 1e-5, label = s)
  }
})

test_that("iFLO and HAiFLO equal hydroweight's within each catchment", {
  fx <- .hw_fixture()
  for (lk in fx$links) {
    pl <- fx$per_link[[lk]]
    for (s in c("iFLO", "HAiFLO")) {
      a <- .vals(terra::mask(pl$ih_O[[s]], pl$roi))
      b <- .vals(terra::mask(pl$hw_O[[s]], pl$roi))
      info <- paste("link", lk, s)
      expect_identical(is.na(a), is.na(b), info = info)
      expect_equal(a, b, tolerance = 1e-5, info = info)
    }
    # the outlet is at distance 0 (weight 1), and excluded from HAiFLO
    cell <- terra::cellFromXY(fx$dem, sf::st_coordinates(pl$outlet))
    expect_equal(.vals(pl$ih_O$iFLO)[cell], 1, tolerance = 1e-6, info = lk)
    expect_true(is.na(.vals(pl$ih_O$HAiFLO)[cell]), info = lk)
    # no negative distance anywhere in the group's layer (weights <= 1)
    expect_lte(max(.vals(pl$ih_O$iFLO), na.rm = TRUE), 1 + 1e-6)
  }
})

# ── Catchment statistics from the same weights ───────────────────────────────

test_that("fasttrib_points() statistics equal hydroweight_attributes() for the same weights", {
  fx <- .hw_fixture()
  future::plan(future::sequential)
  ft <- ihydro::fasttrib_points(
    fx$hy,
    loi_file = fx$loi,
    iDW_file = fx$w,
    link_id = fx$links,
    weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
    loi_numeric_stats = c("mean", "sd", "median", "min", "max", "sum"),
    temp_dir = file.path(fx$wd, "tmp_ft"),
    verbose = FALSE
  )
  slope <- terra::rast(fx$loi$outfile, "slope")
  meta <- sf::read_sf(fx$loi$outfile, "loi_meta")
  cat_vars <- meta$loi_var_nms[meta$loi_type == "cat_rast"]
  lc <- terra::rast(lapply(cat_vars, function(x) terra::rast(fx$loi$outfile, x)))

  for (lk in fx$links) {
    pl <- fx$per_link[[lk]]
    # the slope layer has no NA inside the catchments: hydroweight's
    # weighted mean also counts the weight of cells where the layer is NA
    expect_false(anyNA(.vals(terra::mask(slope, pl$roi))[!is.na(.vals(pl$roi))]))

    dw <- c(
      list(lumped = fx$hw_S$lumped),
      lapply(c(iFLS = "iFLS", HAiFLS = "HAiFLS"), function(s) ihydro::read_ihydro(fx$w, s)),
      pl$ih_O
    )
    hn <- suppressMessages(hydroweight::hydroweight_attributes(
      attributes_dir = fx$wd,
      loi = slope,
      loi_numeric = TRUE,
      loi_numeric_stats = c("distwtd_mean", "distwtd_sd", "mean", "sd", "median", "min", "max", "sum"),
      roi = pl$roi,
      roi_uid = lk,
      roi_uid_col = "link_id",
      distance_weights = dw,
      return_products = FALSE
    ))$attribute_table
    hc <- suppressMessages(hydroweight::hydroweight_attributes(
      attributes_dir = fx$wd,
      loi = lc,
      loi_numeric = FALSE,
      roi = pl$roi,
      roi_uid = lk,
      roi_uid_col = "link_id",
      distance_weights = dw,
      return_products = FALSE
    ))$attribute_table
    fr <- ft[ft$link_id == lk, ]

    for (st in c("mean", "sd", "min", "max", "sum")) {
      expect_equal(
        fr[[paste0("slope_lumped_", st)]], hn[[paste0("slope_", st)]],
        tolerance = 1e-8, info = paste(lk, "lumped", st)
      )
    }
    # exactextractr's interpolated quantile vs the cell median
    expect_equal(
      fr$slope_lumped_median, hn$slope_median,
      tolerance = 1e-4, info = paste(lk, "median")
    )
    for (s in c("iFLS", "HAiFLS", "iFLO", "HAiFLO")) {
      expect_equal(
        fr[[paste0("slope_", s, "_mean")]], hn[[paste0("slope_", s, "_distwtd_mean")]],
        tolerance = 1e-8, info = paste(lk, s, "mean")
      )
      expect_equal(
        fr[[paste0("slope_", s, "_sd")]], hn[[paste0("slope_", s, "_distwtd_sd")]],
        tolerance = 1e-8, info = paste(lk, s, "sd")
      )
    }
    for (s in c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO")) {
      nm <- paste0(cat_vars, "_", s, "_prop")
      expect_equal(
        unlist(fr[nm]), unlist(hc[nm]),
        tolerance = 1e-8, ignore_attr = TRUE, info = paste(lk, s, "prop")
      )
    }
  }
})

# ── .process_input() ──────────────────────────────────────────────────────────

test_that(".process_input() gives the same layers as hydroweight::process_input()", {
  skip_if_not_installed("hydroweight")
  wd <- file.path(tempdir(), "ihydro_hw_pi")
  dir.create(wd, showWarnings = FALSE)
  target <- terra::aggregate(ihydro::ex_data("elev_ned_30m.tif"), 2) # 60 m grid

  cases <- list(
    categorical_vector = list(
      input = ihydro::ex_data("geology.shp"),
      vars = "GEO_NAME",
      rt = "near"
    ),
    categorical_raster = list(input = ihydro::ex_data("landuse_r.tif"), vars = NULL, rt = "near"),
    numeric_raster = list(input = ihydro::ex_data("elev_ned_30m.tif"), vars = NULL, rt = "bilinear")
  )
  for (nm in names(cases)) {
    cs <- cases[[nm]]
    a <- ihydro:::.process_input(
      cs$input,
      input_variable_names = cs$vars,
      align_to = target,
      resample_type = cs$rt,
      working_dir = file.path(wd, paste0("ih_", nm))
    )
    b <- hydroweight::process_input(
      cs$input,
      input_name = nm,
      input_variable_names = cs$vars,
      align_to = target,
      resample_type = cs$rt,
      working_dir = file.path(wd, paste0("hw_", nm))
    )
    expect_equal(terra::nlyr(a), terra::nlyr(b), info = nm)
    expect_true(terra::compareGeom(a, b, stopOnError = FALSE), info = nm)
    if (cs$rt == "near") {
      # one layer per class. The prefixes differ (ihydro: <var>_<class> or
      # <layer name>_<class>; hydroweight: <var>.<class> or
      # <input_name>_<class>), so match the layers by class.
      key <- function(x) sub("^.*[._]", "", x)
      expect_setequal(key(names(a)), key(names(b)))
      b <- b[[match(key(names(a)), key(names(b)))]]
    }
    expect_equal(
      terra::values(a, mat = TRUE),
      terra::values(b, mat = TRUE),
      tolerance = 1e-6,
      ignore_attr = TRUE,
      info = nm
    )
  }
})
