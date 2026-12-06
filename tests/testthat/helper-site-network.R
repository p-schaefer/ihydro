# A stream network with sampling points, built once for the tests of
# autocovariate() and pairwise_matrix()

.site_network_env <- new.env()

# A network with sampling points and the distances between all its links
.site_network_fixture <- function() {
  if (!is.null(.site_network_env$fx)) {
    return(.site_network_env$fx)
  }
  skip_on_cran()
  skip_if_not_installed("whitebox")
  future::plan(future::sequential)

  wd <- file.path(tempdir(), "ihydro_site_network")
  unlink(wd, recursive = TRUE)
  dir.create(wd)
  hydro <- suppressWarnings(ihydro::process_hydrology(
    dem = ihydro::ex_data("elev_ned_30m.tif"),
    output_filename = file.path(wd, "hydro.gpkg"),
    threshold = 1000L,
    burn_streams = ihydro::ex_data("streams.shp"),
    burn_depth = 5,
    depression_corr = "breach",
    points = ihydro::ex_data("sites_nc.shp"),
    site_id_col = "site_id",
    snap_distance = 500,
    break_on_noSnap = FALSE,
    pwise_dist = TRUE,
    pwise_all_links = TRUE
  ))

  snapped <- sf::st_drop_geometry(ihydro::read_ihydro(hydro, "snapped_points"))
  sites <- as.data.frame(ihydro::ex_data("sites_nc.shp"))[, c("site_id", "value")]
  sites$site_id <- as.character(sites$site_id)
  observed <- merge(sites, snapped, by = "site_id")

  # the distance between two links, read from the tables one pair at a time
  fcon <- ihydro::read_ihydro(hydro, "fcon_pwise_dist")
  funcon <- ihydro::read_ihydro(hydro, "funcon_pwise_dist")
  distance_between <- function(target, donor, neighbours = "all") {
    from_upstream <- fcon$directed_path_length[fcon$origin == donor & fcon$destination == target]
    from_downstream <- fcon$directed_path_length[fcon$origin == target & fcon$destination == donor]
    across <- funcon$undirected_path_length[funcon$origin == target & funcon$destination == donor]
    found <- switch(
      neighbours,
      all = c(from_upstream, from_downstream, across),
      flow_connected = c(from_upstream, from_downstream),
      upstream = from_upstream,
      downstream = from_downstream
    )
    if (length(found) == 0L) NA_real_ else found[1]
  }
  # the autocovariate, one target at a time
  by_hand <- function(targets, data, neighbours = "all", range = 2000, prior_weight = 1) {
    prior <- mean(tapply(data$value, data$link_id, mean))
    vapply(
      targets,
      function(target) {
        others <- data[data$link_id != target, ]
        d <- vapply(others$link_id, function(donor) distance_between(target, donor, neighbours), numeric(1))
        k <- ifelse(is.na(d), 0, exp(-d / range))
        (sum(k * others$value) + prior_weight * prior) / (sum(k) + prior_weight)
      },
      numeric(1),
      USE.NAMES = FALSE
    )
  }

  .site_network_env$fx <- list(
    wd = wd,
    hydro = hydro,
    observed = observed,
    links = ihydro::read_ihydro(hydro, "stream_links_attr")$link_id,
    distance_between = distance_between,
    by_hand = by_hand
  )
  .site_network_env$fx
}
