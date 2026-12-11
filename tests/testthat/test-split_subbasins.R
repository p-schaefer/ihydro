library(testthat)

# Subbasins of links split at sampling points, and networks built with none
# of the optional attributes (extra_attr = character(0)).

test_that(".match_extra_attr() takes none, some or all of the attributes", {
  expect_identical(ihydro:::.match_extra_attr(character(0)), character(0))
  expect_identical(ihydro:::.match_extra_attr(NULL), character(0))
  expect_identical(ihydro:::.match_extra_attr("link_slope"), "link_slope")
  expect_identical(
    ihydro:::.match_extra_attr(ihydro:::.extra_attr_choices),
    ihydro:::.extra_attr_choices
  )
  expect_error(ihydro:::.match_extra_attr("slope_of_link"))
  expect_error(ihydro:::.match_extra_attr(1))
})

skip_on_cran()

.split_env <- new.env()

# One conditioned DEM, and two networks built from it: without sampling
# points, and with stream cells as sampling points (several on some links)
.split_fixture <- function() {
  if (!is.null(.split_env$fx)) {
    return(.split_env$fx)
  }
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)

  wd <- file.path(tempdir(), "ihydro_split_subbasins")
  unlink(wd, recursive = TRUE)
  dir.create(wd)
  flowdir <- file.path(wd, "flowdir.gpkg")
  ihydro::process_flowdir(
    dem = ihydro::ex_data("elev_ned_30m.tif"),
    threshold = 1000L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 5,
    depression_corr = "breach",
    output_filename = flowdir
  )

  streams <- ihydro::read_ihydro(ihydro::as_ihydro(flowdir), "dem_streams_d8_sub")
  stream_cells <- which(terra::values(streams, mat = FALSE) == 1)
  set.seed(20261211)
  xy <- terra::xyFromCell(streams, sample(stream_cells, 150))
  sites <- sf::st_as_sf(
    data.frame(xy),
    coords = c("x", "y"),
    crs = sf::st_crs(terra::crs(streams))
  )
  sites$site_id <- paste0("s", seq_len(nrow(sites)))
  sites <- sites[, "site_id"]

  network <- function(name, ...) {
    file <- file.path(wd, paste0(name, ".gpkg"))
    file.copy(flowdir, file)
    ihydro::generate_vectors(ihydro::as_ihydro(file), extra_attr = character(0), ...)
  }
  .split_env$fx <- list(
    wd = wd,
    whole = network("whole"),
    split = network(
      "split",
      points = sites,
      site_id_col = "site_id",
      snap_distance = 60,
      break_on_noSnap = FALSE
    )
  )
  .split_env$fx
}

test_that("generate_vectors(extra_attr = character(0)) computes none of the optional attributes", {
  fx <- .split_fixture()
  attrs <- names(ihydro::read_ihydro(fx$whole, "stream_links_attr"))
  expect_length(intersect(attrs, ihydro:::.extra_attr_choices), 0)
  expect_true(all(c("link_id", "link_lngth", "USChnLn_Fr", "sbbsn_area") %in% attrs))
})

test_that("the pieces of a split link tile its subbasin, one piece per site and outlet", {
  fx <- .split_fixture()
  whole <- ihydro::read_ihydro(fx$whole, "Subbasins_poly")
  split <- ihydro::read_ihydro(fx$split, "Subbasins_poly")
  link_id <- as.numeric(split$link_id)
  base <- floor(link_id)
  split_links <- unique(base[link_id != base])
  expect_gt(length(split_links), 10)
  # some links have several sites
  expect_true(any(table(base[base %in% split_links]) > 2))

  # unsplit links keep their subbasin
  kept <- split[!base %in% split_links, ]
  expect_setequal(as.numeric(kept$link_id), setdiff(as.numeric(whole$link_id), split_links))
  expect_equal(
    as.numeric(kept$sbbsn_area[order(as.numeric(kept$link_id))]),
    as.numeric(whole$sbbsn_area[match(sort(as.numeric(kept$link_id)), as.numeric(whole$link_id))])
  )

  # the pieces of a split link add up to its subbasin, and do not overlap
  for (lk in split_links) {
    pieces <- split[base == lk, ]
    original <- whole[as.numeric(whole$link_id) == lk, ]
    expect_equal(sum(as.numeric(pieces$sbbsn_area)), as.numeric(original$sbbsn_area))
    expect_equal(
      as.numeric(sf::st_area(sf::st_union(pieces))),
      as.numeric(original$sbbsn_area)
    )
  }

  # every link of the split network has one subbasin, which holds its outlet
  links <- ihydro::read_ihydro(fx$split, "stream_links")
  expect_setequal(as.numeric(split$link_id), as.numeric(links$link_id))
  at_outlet <- sf::st_join(links, dplyr::select(split, subbasin = link_id), join = sf::st_within)
  expect_equal(as.numeric(at_outlet$subbasin), as.numeric(at_outlet$link_id))
  attrs <- ihydro::read_ihydro(fx$split, "stream_links_attr")
  expect_false(anyNA(attrs$sbbsn_area))
})

test_that("fasttrib_points() works on a network without USChnLn_To", {
  fx <- .split_fixture()
  skip_if_not_installed("exactextractr")
  hy <- ihydro::trace_flowpaths(fx$split)
  lc <- ihydro::ex_data("landuse_r.tif")
  names(lc) <- "lc"
  lc_fp <- file.path(fx$wd, "lc.tif")
  terra::writeRaster(lc, lc_fp, overwrite = TRUE)
  loi <- file.path(fx$wd, "loi.gpkg")
  ihydro::process_loi(input = hy, num_inputs = list(lc = lc_fp), output_filename = loi)

  attrs <- ihydro::read_ihydro(hy, "stream_links_attr")
  ids <- utils::head(as.character(attrs$link_id[attrs$link_lngth > 0]), 6)
  out <- ihydro::fasttrib_points(
    input = hy,
    loi_file = loi,
    link_id = ids,
    weighting_scheme = "lumped",
    loi_numeric_stats = c("mean", "median")
  )
  expect_setequal(as.character(out$link_id), ids)
  expect_false(anyNA(out$lc_lumped_median))
})
