# pairwise_matrix() and combine_networks()

test_that("combine_networks() joins the matrices with the value asked for between them", {
  networks <- list(
    "1" = matrix(
      c(0, 100, 250, 100, 0, 150, 250, 150, 0),
      nrow = 3,
      dimnames = list(c("1", "2", "3"), c("1", "2", "3"))
    ),
    "7" = matrix(c(0, 400, 400, 0), nrow = 2, dimnames = list(c("7", "8"), c("7", "8"))),
    "9" = matrix(0, nrow = 1, dimnames = list("9", "9"))
  )

  combined <- combine_networks(networks, between = Inf)
  expect_identical(rownames(combined), c("1", "2", "3", "7", "8", "9"))
  expect_identical(colnames(combined), rownames(combined))
  # within the networks: as they were
  expect_identical(combined[1:3, 1:3], networks[["1"]])
  expect_identical(combined[4:5, 4:5], networks[["7"]])
  expect_identical(combined["9", "9"], 0)
  # between them: the value asked for, everywhere else
  expect_true(all(is.infinite(combined[1:3, 4:6])))
  expect_true(all(is.infinite(combined[4:5, c(1:3, 6)])))
  expect_true(isSymmetric(combined))
  expect_identical(sum(is.infinite(combined)), 36L - 9L - 4L - 1L)

  expect_true(all(combine_networks(networks, between = 1000)[1:3, 4:5] == 1000))
  expect_true(all(is.na(combine_networks(networks, between = NA)[1:3, 4:5])))

  # the value between networks has no default, and the input is checked
  expect_error(combine_networks(networks), "between")
  expect_error(combine_networks(networks, between = c(1, 2)), "between")
  expect_error(combine_networks(networks, between = "far"), "between")
  expect_error(combine_networks(list(matrix(0, 2, 2)), between = 1), "row and column names")
  expect_error(combine_networks(networks[c(1, 1)], between = 1), "more than one")
})

test_that("pairwise_matrix() gives one symmetric matrix of stream distances per network", {
  fx <- .site_network_fixture()
  obs <- fx$observed

  distances <- ihydro::pairwise_matrix(fx$hydro)

  expect_type(distances, "list")
  # every sampled reach is in one matrix, and only once
  reaches <- unlist(lapply(distances, rownames), use.names = FALSE)
  expect_setequal(reaches, obs$link_id)
  expect_identical(anyDuplicated(reaches), 0L)
  # a network is named after its outlet: the reach without a reach downstream
  attrs <- ihydro::read_ihydro(fx$hydro, "stream_links_attr")
  expect_true(all(names(distances) %in% attrs$link_id[is.na(attrs$dslink_id1)]))
  expect_gt(length(distances), 1L)

  for (m in distances) {
    expect_true(is.matrix(m) && is.numeric(m))
    expect_identical(rownames(m), colnames(m))
    expect_true(isSymmetric(m))
    expect_true(all(diag(m) == 0))
    # in a network, every two reaches have a distance
    expect_false(anyNA(m))
    expect_true(all(m[upper.tri(m)] > 0))
  }

  # the distances are those of the tables
  largest <- distances[[which.max(vapply(distances, nrow, integer(1)))]]
  ids <- rownames(largest)[seq_len(min(8L, nrow(largest)))]
  for (a in ids) {
    for (b in setdiff(ids, a)) {
      expect_equal(largest[a, b], fx$distance_between(a, b))
    }
  }
  # reaches of different networks have no distance in the tables
  first <- rownames(distances[[1]])[1]
  other <- rownames(distances[[2]])[1]
  expect_true(is.na(fx$distance_between(first, other)))
})

test_that("the other measures are dissimilarities made from the same pairs", {
  fx <- .site_network_fixture()
  stream <- ihydro::pairwise_matrix(fx$hydro)
  connected <- ihydro::pairwise_matrix(fx$hydro, measure = "flow_connected")
  shared <- ihydro::pairwise_matrix(fx$hydro, measure = "shared_catchment")
  tail_up <- ihydro::pairwise_matrix(fx$hydro, measure = "tail_up", range = 3000)

  expect_identical(names(connected), names(stream))
  expect_identical(lapply(shared, dimnames), lapply(stream, dimnames))

  fcon <- ihydro::read_ihydro(fx$hydro, "fcon_pwise_dist")
  for (network in names(stream)) {
    s <- stream[[network]]
    fc <- connected[[network]]
    sh <- shared[[network]]
    tu <- tail_up[[network]]
    off_diagonal <- row(s) != col(s)

    # flow-connected: the stream distance, or NA on different branches
    expect_equal(fc[!is.na(fc)], s[!is.na(fc)])
    is_connected <- !is.na(fc) & off_diagonal
    by_table <- outer(rownames(s), colnames(s), Vectorize(function(a, b) {
      !is.na(fx$distance_between(a, b, "flow_connected"))
    }))
    expect_identical(unname(is_connected), by_table & off_diagonal)

    # shared catchment: 1 on different branches, less for connected pairs
    expect_true(all(sh >= 0 & sh <= 1))
    expect_true(all(diag(sh) == 0))
    expect_true(all(sh[!is_connected & off_diagonal] == 1))
    expect_true(all(sh[is_connected] < 1))
    expect_true(isSymmetric(sh))

    # tail-up: close and sharing water
    expect_equal(
      tu[is_connected],
      1 - sqrt(1 - sh[is_connected]) * exp(-s[is_connected] / 3000)
    )
    expect_true(all(tu[!is_connected & off_diagonal] == 1))
    expect_true(all(tu >= 0 & tu <= 1))
  }

  # a share from the table: the upstream catchment over the downstream one
  pair <- fcon[fcon$origin != fcon$destination &
    fcon$origin %in% fx$observed$link_id &
    fcon$destination %in% fx$observed$link_id, ][1, ]
  of_pair <- shared[[which(vapply(shared, function(m) pair$origin %in% rownames(m), logical(1)))]]
  expect_equal(of_pair[pair$origin, pair$destination], 1 - pair$prop_shared_catchment)
  expect_equal(of_pair[pair$destination, pair$origin], 1 - pair$prop_shared_catchment)

  expect_error(ihydro::pairwise_matrix(fx$hydro, measure = "tail_up"), "range")
  expect_error(ihydro::pairwise_matrix(fx$hydro, measure = "manhattan"), "measure")
})

test_that("straight-line distances come by network, or as one matrix", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  outlets <- ihydro::read_ihydro(fx$hydro, "stream_links")

  by_network <- ihydro::pairwise_matrix(fx$hydro, measure = "euclidean")
  expect_identical(
    lapply(by_network, dimnames),
    lapply(ihydro::pairwise_matrix(fx$hydro), dimnames)
  )
  whole <- ihydro::pairwise_matrix(fx$hydro, measure = "euclidean", by_network = FALSE)
  expect_true(is.matrix(whole))
  expect_setequal(rownames(whole), obs$link_id)
  expected <- units::drop_units(sf::st_distance(outlets[match(rownames(whole), outlets$link_id), ]))
  expect_equal(unname(whole), unname(expected))
  for (m in by_network) {
    expect_equal(m, whole[rownames(m), colnames(m)])
  }
  # along the streams is never shorter than in a straight line
  stream <- ihydro::pairwise_matrix(fx$hydro)
  for (network in names(stream)) {
    expect_true(all(stream[[network]] >= by_network[[network]] - 1e-6))
  }

  # one matrix of all reaches exists for straight-line distances only
  expect_error(ihydro::pairwise_matrix(fx$hydro, by_network = FALSE), "combine_networks")
})

test_that("the reaches are those asked for, in their order", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  all_sites <- ihydro::pairwise_matrix(fx$hydro)

  # some sites, by site ID, in the order given
  some <- rev(obs$site_id[c(2, 5, 9, 14)])
  by_site <- ihydro::pairwise_matrix(fx$hydro, sample_points = some)
  expect_setequal(unlist(lapply(by_site, rownames)), obs$link_id[match(some, obs$site_id)])
  for (m in by_site) {
    network <- all_sites[[which(vapply(all_sites, function(a) rownames(m)[1] %in% rownames(a), logical(1)))]]
    expect_equal(m, network[rownames(m), colnames(m)])
    expect_identical(rownames(m), intersect(obs$link_id[match(some, obs$site_id)], rownames(m)))
  }

  # reaches without a sampling point, in the order given, and all reaches
  unsampled <- rev(setdiff(fx$links, obs$link_id)[1:30])
  by_link <- ihydro::pairwise_matrix(fx$hydro, link_id = unsampled)
  expect_setequal(unlist(lapply(by_link, rownames)), unsampled)
  for (m in by_link) {
    expect_identical(rownames(m), intersect(unsampled, rownames(m)))
  }
  everything <- ihydro::pairwise_matrix(fx$hydro, all_reaches = TRUE)
  expect_setequal(unlist(lapply(everything, rownames)), fx$links)
  attrs <- ihydro::read_ihydro(fx$hydro, "stream_links_attr")
  expect_setequal(names(everything), attrs$link_id[is.na(attrs$dslink_id1)])
  expect_false(any(vapply(everything, anyNA, logical(1))))
  # the sampled reaches have the same distances in it
  network <- everything[[names(all_sites)[1]]]
  expect_equal(network[rownames(all_sites[[1]]), colnames(all_sites[[1]])], all_sites[[1]])

  expect_error(
    ihydro::pairwise_matrix(fx$hydro, sample_points = some, all_reaches = TRUE),
    "not both"
  )
  expect_error(ihydro::pairwise_matrix(list()), "ihydro")
})

test_that("pairwise_matrix() says when distances were not computed for the reaches", {
  fx <- .site_network_fixture()
  sampled_only <- file.path(fx$wd, "sampled_only_matrix.gpkg")
  unlink(sampled_only)
  file.copy(fx$hydro$outfile, sampled_only)
  hydro <- ihydro::generate_pdist(ihydro::as_ihydro(sampled_only), pwise_all_links = FALSE)

  # the default of generate_pdist() is enough for the sampled reaches ...
  expect_equal(ihydro::pairwise_matrix(hydro), ihydro::pairwise_matrix(fx$hydro))
  # ... but not for the others, unless in a straight line
  expect_error(ihydro::pairwise_matrix(hydro, all_reaches = TRUE), "pwise_all_links")
  expect_no_error(ihydro::pairwise_matrix(hydro, all_reaches = TRUE, measure = "euclidean"))
})

test_that("clusters of a combined matrix keep each network together", {
  fx <- .site_network_fixture()
  distances <- ihydro::pairwise_matrix(fx$hydro)
  network_of <- rep(names(distances), vapply(distances, nrow, integer(1)))

  far_apart <- 2 * max(unlist(distances))
  combined <- ihydro::combine_networks(distances, between = far_apart)
  expect_identical(rownames(combined), unlist(lapply(distances, rownames), use.names = FALSE))

  # with at least as many clusters as networks, no cluster spans two networks
  groups <- stats::cutree(stats::hclust(stats::as.dist(combined)), k = length(distances) + 2L)
  networks_per_group <- tapply(network_of, groups, function(n) length(unique(n)))
  expect_true(all(networks_per_group == 1L))
  # and cut into as many clusters as networks, the clusters are the networks
  by_network <- stats::cutree(stats::hclust(stats::as.dist(combined)), k = length(distances))
  expect_identical(length(unique(paste(by_network, network_of))), length(distances))
})
