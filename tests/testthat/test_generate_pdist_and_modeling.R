library(testthat)

skip_on_cran()

# Test generate_pdist and basic modeling pipeline pieces using small dataset

test_that("generate_pdist creates pairwise tables and can be used for clustering", {
  skip_if_not_installed("whitebox")

  dem <- ihydro::ex_data("elev_ned_30m.tif")
  streams <- ihydro::ex_data("streams.shp")
  points <- ihydro::ex_data("sites_nc.shp")

  out_gpkg <- file.path(tempdir(), "test_pdist.gpkg")
  if (file.exists(out_gpkg)) file.remove(out_gpkg)

  hydro_out <- ihydro::process_hydrology(
    dem = dem,
    output_filename = out_gpkg,
    burn_streams = streams,
    burn_depth = 5,
    threshold = 300L,
    points = points,
    site_id_col = "site_id",
    break_on_noSnap = FALSE,
    pwise_dist = FALSE,
    return_products = TRUE,
    verbose = FALSE
  )

  pd <- ihydro::generate_pdist(hydro_out, return_products = TRUE, pwise_all_links = FALSE)
  expect_s3_class(pd, "ihydro")
  layers <- ihydro::ihydro_layers(pd)
  expect_true(any(grepl("pwise_dist", layers$layer_name)))

  # quick clustering on pairwise dist from pd$pwise_dist if present
  if (!is.null(pd$pwise_dist)) {
    dmat <- pd$pwise_dist
    expect_true(is.data.frame(dmat) || inherits(dmat, "tbl"))
  }

  # ── All-link distances agree with shortest paths on a node graph ────────
  # Node "c_<j>" is the upstream end of link j (the confluence above it).
  # Link i is an edge from c_i to the upstream end of its downstream link (or
  # to "out_<i>" at a network outlet), split at a node "m_i" at its midpoint.
  con <- DBI::dbConnect(RSQLite::SQLite(), out_gpkg)
  links <- DBI::dbGetQuery(
    con,
    "SELECT link_id, link_lngth, dslink_id1, site_id FROM stream_links_attr"
  )
  DBI::dbDisconnect(con)
  # links ending at a sampling point are exactly those with a decimal link_id
  sampled <- as.numeric(links$link_id) != floor(as.numeric(links$link_id))
  expect_true(any(sampled))
  expect_equal(sampled, !is.na(links$site_id))
  ds <- stats::setNames(as.character(links$dslink_id1), links$link_id)
  ds[!ds %in% links$link_id] <- NA
  len <- stats::setNames(links$link_lngth, links$link_id)
  down <- ifelse(is.na(ds), paste0("out_", names(ds)), paste0("c_", ds))
  g <- igraph::graph_from_data_frame(
    rbind(
      data.frame(from = paste0("c_", names(ds)), to = paste0("m_", names(ds)), weight = len / 2),
      data.frame(from = paste0("m_", names(ds)), to = down, weight = len / 2)
    ),
    directed = FALSE
  )
  pts <- list(
    midpoint = stats::setNames(paste0("m_", names(ds)), names(ds)),
    outlet = stats::setNames(down, names(ds)),
    site_outlet = stats::setNames(
      ifelse(sampled, down, paste0("m_", names(ds))),
      names(ds)
    )
  )

  for (position in names(pts)) {
    gp <- tempfile(fileext = ".gpkg")
    file.copy(out_gpkg, gp)
    res <- suppressMessages(ihydro::generate_pdist(
      ihydro::as.ihydro(gp),
      return_products = TRUE,
      pwise_all_links = TRUE,
      position = position
    ))
    pt <- pts[[position]]
    u <- unique(pt)
    dg <- igraph::distances(g, u, u)
    graph_dist <- function(tab) {
      dg[cbind(pt[as.character(tab$origin)], pt[as.character(tab$destination)])]
    }
    fcon <- res$fcon_pwise_dist
    funcon <- res$funcon_pwise_dist
    # every ordered pair in one network: connected pairs are listed once (from
    # the upstream link), so count them twice apart from a link with itself
    n_self <- sum(fcon$origin == fcon$destination)
    expect_equal(n_self, length(pt))
    expect_equal(
      2 * nrow(fcon) - n_self + nrow(funcon),
      sum(is.finite(dg[pt, pt]))
    )
    expect_equal(fcon$directed_path_length, graph_dist(fcon), tolerance = 1e-6)
    expect_equal(funcon$undirected_path_length, graph_dist(funcon), tolerance = 1e-6)
    expect_true(all(fcon$directed_path_length[fcon$origin == fcon$destination] == 0))
    unlink(gp)
  }
})
