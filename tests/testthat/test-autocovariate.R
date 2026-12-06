# autocovariate() and step_autocovariate()

# ── The arithmetic, on tables written by hand ─────────────────────────────────

test_that("neighbours are summed with their kernel weight, by target", {
  donors <- tibble::tibble(
    link_id = c("a", "b", "c"),
    weight = c(1, 2, 1), # b has two observations
    weighted_sum = c(10, 8, 0)
  )
  pairs <- data.frame(
    target = c("a", "a", "b", "x"),
    donor = c("b", "c", "a", "c"),
    distance = c(0, 1000, 0, 500)
  )
  halves_per_km <- function(d) 0.5^(d / 1000)

  sums <- ihydro:::.neighbour_sums(pairs, c("x", "a", "lonely", "b"), donors, halves_per_km)

  # in the order of the targets; a target without neighbours has zeros
  expect_equal(sums$weight, c(0.5^0.5 * 1, 2 + 0.5 * 1, 0, 1))
  expect_equal(sums$weighted_sum, c(0, 8 + 0, 0, 10))
  expect_identical(sums$n_neighbours, c(1L, 2L, 0L, 1L))

  # a neighbour with a kernel weight of 0 is not counted
  within_600m <- function(d) as.numeric(d <= 600)
  expect_identical(
    ihydro:::.neighbour_sums(pairs, c("a", "x"), donors, within_600m)$n_neighbours,
    c(1L, 1L)
  )
})

test_that("the prior is the value without neighbours, and weighs as one observation", {
  sums <- data.frame(weight = c(0, 1, 9), weighted_sum = c(0, 1, 9), n_neighbours = c(0L, 1L, 9L))

  # neighbours that all have a response of 1, prior 0.2
  expect_equal(
    ihydro:::.shrink_to_prior(sums, prior = 0.2, prior_weight = 1),
    c(0.2, (1 + 0.2) / 2, (9 + 0.2) / 10)
  )
  # without a prior: the mean of the neighbours, and NA when there are none
  expect_equal(
    ihydro:::.shrink_to_prior(sums, prior = 0.2, prior_weight = 0),
    c(NA, 1, 1)
  )
})

test_that("kernels fall with distance as documented, and are checked", {
  d <- c(0, 1000, 2000)
  expect_equal(ihydro:::.distance_kernel("exponential", 2000)(d), exp(-d / 2000))
  expect_equal(ihydro:::.distance_kernel("gaussian", 2000)(d), exp(-(d / 2000)^2))
  expect_equal(ihydro:::.distance_kernel("inverse", 2000)(d), 1 / (1 + d / 2000))
  expect_equal(ihydro:::.distance_kernel(function(d) d * 0 + 3, NULL)(d), c(3, 3, 3))

  expect_error(ihydro:::.distance_kernel("exponential", NULL), "range")
  expect_error(ihydro:::.distance_kernel("exponential", -1), "range")
  expect_error(ihydro:::.distance_kernel("tricube", 1000), "kernel")
  expect_error(ihydro:::.distance_kernel(function(d) -d, NULL)(d), "kernel")
  expect_error(ihydro:::.distance_kernel(function(d) 1, NULL)(d), "kernel")
})

test_that("flow_connected and direction choose the neighbours", {
  expect_identical(ihydro:::.neighbour_set(FALSE, "both"), "all")
  expect_identical(ihydro:::.neighbour_set(TRUE, "both"), "flow_connected")
  # a direction is flow-connected by definition
  expect_identical(ihydro:::.neighbour_set(FALSE, "upstream"), "upstream")
  expect_identical(ihydro:::.neighbour_set(TRUE, "downstream"), "downstream")
  expect_error(ihydro:::.neighbour_set(FALSE, "sideways"), "direction")
  expect_error(ihydro:::.neighbour_set("yes", "both"), "flow_connected")
})

# ── On a stream network (the fixture is in helper-site-network.R) ─────────────

test_that("autocovariate() is the weighted mean of the other reaches, shrunk to the prior", {
  fx <- .site_network_fixture()
  obs <- fx$observed

  nearby <- ihydro::autocovariate(fx$hydro, obs, "value", range = 2000)

  expect_s3_class(nearby, "tbl_df")
  expect_named(nearby, c("link_id", "site_id", "autocovariate", "n_neighbours", "neighbour_weight"))
  expect_setequal(nearby$link_id, obs$link_id)
  expect_equal(attr(nearby, "prior"), mean(obs$value))
  expect_equal(nearby$autocovariate, fx$by_hand(nearby$link_id, obs), tolerance = 1e-12)
  # between the smallest and the largest response
  expect_true(all(nearby$autocovariate >= min(obs$value) & nearby$autocovariate <= max(obs$value)))

  # the same from link IDs, and from the sites of a SpatVector
  by_link <- ihydro::autocovariate(fx$hydro, obs[, c("link_id", "value")], "value", range = 2000)
  expect_equal(by_link$autocovariate, nearby$autocovariate[match(by_link$link_id, nearby$link_id)])
  from_vector <- suppressWarnings(
    ihydro::autocovariate(fx$hydro, ihydro::ex_data("sites_nc.shp"), "value", range = 2000)
  )
  expect_equal(from_vector$autocovariate[match(nearby$link_id, from_vector$link_id)], nearby$autocovariate)
})

test_that("the neighbours are those asked for", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  nearby <- function(...) ihydro::autocovariate(fx$hydro, obs, "value", range = 2000, ...)

  all_reaches <- nearby()
  connected <- nearby(flow_connected = TRUE)
  upstream <- nearby(direction = "upstream")
  downstream <- nearby(direction = "downstream")

  expect_equal(connected$autocovariate, fx$by_hand(connected$link_id, obs, "flow_connected"), tolerance = 1e-12)
  expect_equal(upstream$autocovariate, fx$by_hand(upstream$link_id, obs, "upstream"), tolerance = 1e-12)
  expect_equal(downstream$autocovariate, fx$by_hand(downstream$link_id, obs, "downstream"), tolerance = 1e-12)

  # a flow-connected reach is upstream or downstream, and never both
  expect_identical(connected$n_neighbours, upstream$n_neighbours + downstream$n_neighbours)
  expect_equal(connected$neighbour_weight, upstream$neighbour_weight + downstream$neighbour_weight)
  expect_true(all(all_reaches$n_neighbours >= connected$n_neighbours))
  expect_gt(sum(all_reaches$n_neighbours), sum(connected$n_neighbours))
  # a direction is flow-connected whatever the toggle says
  expect_identical(nearby(direction = "upstream", flow_connected = FALSE), upstream)
  # every site upstream of a site has that site downstream of it
  expect_identical(sum(upstream$n_neighbours), sum(downstream$n_neighbours))
})

test_that("straight-line distances are those between the ends of the reaches", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  outlets <- ihydro::read_ihydro(fx$hydro, "stream_links")
  outlets <- outlets[match(obs$link_id, outlets$link_id), ]
  d <- units::drop_units(sf::st_distance(outlets))
  k <- exp(-d / 1500)
  diag(k) <- 0
  expected <- as.vector((k %*% obs$value + mean(obs$value)) / (rowSums(k) + 1))

  straight <- ihydro::autocovariate(fx$hydro, obs, "value", range = 1500, distance = "euclidean")
  expect_equal(straight$autocovariate[match(obs$link_id, straight$link_id)], expected, tolerance = 1e-10)
  expect_true(all(straight$n_neighbours == nrow(obs) - 1L))
  # in blocks of targets, as for many reaches
  sums <- function(block_size) {
    donors <- ihydro:::.autocovariate_donors(fx$hydro, obs, "value", NULL, "link_id")
    ihydro:::.euclidean_neighbour_sums(
      fx$hydro, obs$link_id, donors, function(d) exp(-d / 1500), Inf, FALSE,
      block_size = block_size
    )
  }
  expect_equal(sums(7L), sums(1000L))

  # the flow-connected reaches only, at their straight-line distance: the
  # same neighbours as along the streams, each at most as far
  connected <- ihydro::autocovariate(
    fx$hydro, obs, "value", range = 1500, distance = "euclidean", flow_connected = TRUE
  )
  along <- ihydro::autocovariate(fx$hydro, obs, "value", range = 1500, flow_connected = TRUE)
  expect_identical(connected$n_neighbours, along$n_neighbours)
  expect_true(all(connected$neighbour_weight >= along$neighbour_weight - 1e-9))
})

test_that("max_distance, the prior and a reach's own observations behave as documented", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  nearby <- function(...) ihydro::autocovariate(fx$hydro, obs, "value", ...)

  # a cut-off is a kernel that is 0 beyond it
  cut <- nearby(range = 2000, max_distance = 3000)
  as_kernel <- nearby(kernel = function(d) exp(-d / 2000) * (d <= 3000))
  expect_equal(cut$autocovariate, as_kernel$autocovariate)
  expect_identical(cut$n_neighbours, as_kernel$n_neighbours)
  expect_true(all(cut$n_neighbours <= nearby(range = 2000)$n_neighbours))

  # nothing within 1 m: the prior, or NA without one
  alone <- nearby(range = 2000, max_distance = 1)
  expect_true(all(alone$n_neighbours == 0L))
  expect_equal(alone$autocovariate, rep(mean(obs$value), nrow(alone)))
  expect_equal(nearby(range = 2000, max_distance = 1, prior = 0)$autocovariate, rep(0, nrow(alone)))
  expect_true(all(is.na(nearby(range = 2000, max_distance = 1, prior_weight = 0)$autocovariate)))

  # with its own observation, at distance 0: half way to the prior
  own <- nearby(range = 2000, max_distance = 1, include_self = TRUE)
  expect_equal(
    own$autocovariate,
    (obs$value[match(own$link_id, obs$link_id)] + mean(obs$value)) / 2
  )

  # without a prior: the plain weighted mean of the neighbours
  no_prior <- nearby(range = 2000, prior_weight = 0)
  expect_equal(no_prior$autocovariate, fx$by_hand(no_prior$link_id, obs, prior_weight = 0), tolerance = 1e-12)
})

test_that("each observation counts, and weights stand for observations", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  # three surveys at the first five reaches, with different responses
  surveys <- rbind(obs, transform(obs[1:5, ], value = value + 2), transform(obs[1:5, ], value = value - 1))

  from_surveys <- ihydro::autocovariate(fx$hydro, surveys, "value", range = 2000)
  # the same data summarised by reach, with the number of surveys as weight
  by_reach <- stats::aggregate(value ~ site_id + link_id, data = surveys, FUN = mean)
  by_reach$n <- as.numeric(table(surveys$link_id)[by_reach$link_id])
  from_reaches <- ihydro::autocovariate(fx$hydro, by_reach, "value", weights = "n", range = 2000)

  expect_equal(
    from_reaches$autocovariate[match(from_surveys$link_id, from_reaches$link_id)],
    from_surveys$autocovariate
  )
  # the prior is the mean of the reach means, not of the surveys
  expect_equal(attr(from_surveys, "prior"), mean(by_reach$value))
  # a logical response is a share
  presence <- transform(obs, present = value > 4)
  share <- ihydro::autocovariate(fx$hydro, presence, "present", range = 2000)
  expect_true(all(share$autocovariate >= 0 & share$autocovariate <= 1))
  expect_equal(attr(share, "prior"), mean(presence$present))

  # rows without a response, and reaches outside the network, are left out
  with_gaps <- rbind(obs, data.frame(site_id = c("nowhere", obs$site_id[1]), value = c(1, NA), link_id = NA))
  expect_warning(
    gaps <- ihydro::autocovariate(fx$hydro, with_gaps[, c("site_id", "value")], "value", range = 2000),
    "not in the stream network"
  )
  expect_equal(gaps$autocovariate, ihydro::autocovariate(fx$hydro, obs, "value", range = 2000)$autocovariate)
})

test_that("held-out reaches get a value from the training reaches only", {
  fx <- .site_network_fixture()
  obs <- fx$observed
  training <- obs[seq(1, nrow(obs), by = 2), ]
  held_out <- obs[seq(2, nrow(obs), by = 2), ]

  for_all <- ihydro::autocovariate(fx$hydro, training, "value", range = 2000, sample_points = obs$site_id)
  expect_setequal(for_all$link_id, obs$link_id)
  expect_equal(for_all$autocovariate, fx$by_hand(for_all$link_id, training), tolerance = 1e-12)

  # the training reaches: as when only they are asked for
  only_training <- ihydro::autocovariate(fx$hydro, training, "value", range = 2000)
  expect_equal(
    for_all$autocovariate[match(only_training$link_id, for_all$link_id)],
    only_training$autocovariate
  )

  # reaches without a sampling point, by link ID
  unsampled <- setdiff(fx$links, obs$link_id)[1:25]
  for_links <- ihydro::autocovariate(fx$hydro, obs, "value", range = 2000, link_id = unsampled)
  expect_identical(for_links$link_id, unsampled)
  expect_equal(for_links$autocovariate, fx$by_hand(unsampled, obs), tolerance = 1e-12)
})

test_that("autocovariate() says what is missing", {
  fx <- .site_network_fixture()
  obs <- fx$observed

  expect_error(ihydro::autocovariate(fx$hydro, obs, "value"), "range")
  expect_error(ihydro::autocovariate(fx$hydro, obs, "response", range = 2000), "no column")
  expect_error(ihydro::autocovariate(fx$hydro, transform(obs, value = "high"), "value", range = 2000), "numeric or logical")
  expect_error(ihydro::autocovariate(fx$hydro, obs["value"], "value", range = 2000), "which reach")
  expect_error(ihydro::autocovariate(fx$hydro, obs, "value", range = 2000, distance = "upstream"), "distance")
  expect_error(ihydro::autocovariate(fx$hydro, obs, "value", range = 2000, prior_weight = -1), "prior_weight")
  expect_error(ihydro::autocovariate(list(), obs, "value", range = 2000), "ihydro")

  # distances from the sampled reaches only (the default of generate_pdist())
  sampled_only <- file.path(fx$wd, "sampled_only.gpkg")
  unlink(sampled_only)
  file.copy(fx$hydro$outfile, sampled_only)
  hydro <- ihydro::generate_pdist(ihydro::as_ihydro(sampled_only), pwise_all_links = FALSE)
  # enough for the sampled reaches ...
  expect_equal(
    ihydro::autocovariate(hydro, obs, "value", range = 2000),
    ihydro::autocovariate(fx$hydro, obs, "value", range = 2000)
  )
  # ... and for what is upstream of any reach, but not for the rest
  unsampled <- setdiff(fx$links, obs$link_id)[1:25]
  expect_equal(
    ihydro::autocovariate(hydro, obs, "value", range = 2000, link_id = unsampled, direction = "upstream"),
    ihydro::autocovariate(fx$hydro, obs, "value", range = 2000, link_id = unsampled, direction = "upstream")
  )
  expect_error(
    ihydro::autocovariate(hydro, obs, "value", range = 2000, link_id = unsampled),
    "pwise_all_links"
  )
  # straight-line distances to all reaches need no table
  expect_no_error(
    ihydro::autocovariate(hydro, obs, "value", range = 2000, link_id = unsampled, distance = "euclidean")
  )
})

test_that("autocovariate() writes nothing to the GeoPackage", {
  fx <- .site_network_fixture()
  before <- tools::md5sum(fx$hydro$outfile)
  ihydro::autocovariate(fx$hydro, fx$observed, "value", range = 2000)
  ihydro::autocovariate(fx$hydro, fx$observed, "value", range = 2000, distance = "euclidean", flow_connected = TRUE)
  expect_identical(tools::md5sum(fx$hydro$outfile), before)
})

# ── As a recipe step ──────────────────────────────────────────────────────────

test_that("step_autocovariate() learns from the training data, and only from it", {
  skip_if_not_installed("recipes")
  fx <- .site_network_fixture()
  obs <- fx$observed
  training <- obs[seq(1, nrow(obs), by = 2), ]
  held_out <- obs[seq(2, nrow(obs), by = 2), ]

  rec <- recipes::recipe(value ~ ., data = training) |>
    recipes::update_role(site_id, link_id, new_role = "id") |>
    ihydro::step_autocovariate(value, input = fx$hydro, range = 2000, direction = "upstream") |>
    ihydro::step_autocovariate(value, input = fx$hydro, range = 2000, direction = "downstream") |>
    ihydro::step_autocovariate(recipes::all_outcomes(), input = fx$hydro, range = 2000)
  expect_message(print(rec), "upstream neighbours")
  prepared <- recipes::prep(rec, training = training)

  # the training rows: each from the other training reaches
  baked <- recipes::bake(prepared, new_data = NULL)
  expect_named(
    baked,
    c("site_id", "link_id", "value", "autocov_upstream_value", "autocov_downstream_value", "autocov_value"),
    ignore.order = TRUE
  )
  direct <- function(targets, ...) {
    out <- ihydro::autocovariate(fx$hydro, training, "value", range = 2000, link_id = targets, ...)
    out$autocovariate[match(targets, out$link_id)]
  }
  expect_equal(baked$autocov_value, direct(training$link_id))
  expect_equal(baked$autocov_upstream_value, direct(training$link_id, direction = "upstream"))
  expect_equal(baked$autocov_downstream_value, direct(training$link_id, direction = "downstream"))

  # held-out rows: from the training reaches. Their response is not read:
  # any value, or no column at all, gives the same
  new <- recipes::bake(prepared, new_data = held_out)
  expect_equal(new$autocov_value, direct(held_out$link_id))
  expect_equal(new$autocov_upstream_value, direct(held_out$link_id, direction = "upstream"))
  shuffled <- transform(held_out, value = rev(value) * 100)
  expect_equal(recipes::bake(prepared, new_data = shuffled)$autocov_value, new$autocov_value)
  without_response <- recipes::bake(prepared, new_data = held_out[, c("site_id", "link_id")])
  expect_equal(without_response$autocov_value, new$autocov_value)

  # the new columns are predictors
  roles <- summary(prepared)
  expect_identical(
    roles$role[match(c("autocov_upstream_value", "autocov_value"), roles$variable)],
    c("predictor", "predictor")
  )
  tidied <- recipes::tidy(prepared, number = 1)
  expect_identical(tidied$column, "autocov_upstream_value")
  expect_identical(tidied$reaches, nrow(training))
  expect_equal(tidied$prior, mean(training$value))
  expect_identical(recipes::required_pkgs(prepared$steps[[1]]), "ihydro")
})

test_that("step_autocovariate() handles repeated reaches, unknown reaches and its arguments", {
  skip_if_not_installed("recipes")
  fx <- .site_network_fixture()
  obs <- fx$observed[, c("link_id", "value")]
  # two surveys at every reach
  surveys <- rbind(obs, transform(obs, value = value + 1))

  rec <- recipes::recipe(value ~ ., data = surveys) |>
    recipes::update_role(link_id, new_role = "id") |>
    ihydro::step_autocovariate(
      value,
      input = fx$hydro,
      distance = "euclidean",
      kernel = function(d) as.numeric(d <= 4000),
      prefix = "within_4km"
    )
  prepared <- recipes::prep(rec, training = surveys)
  baked <- recipes::bake(prepared, new_data = NULL)
  expect_true("within_4km_value" %in% names(baked))
  # the two surveys of a reach get the same value, without each other's response
  expect_equal(baked$within_4km_value[seq_len(nrow(obs))], baked$within_4km_value[nrow(obs) + seq_len(nrow(obs))])
  direct <- ihydro::autocovariate(
    fx$hydro, surveys, "value", distance = "euclidean", kernel = function(d) as.numeric(d <= 4000)
  )
  expect_equal(baked$within_4km_value[seq_len(nrow(obs))], direct$autocovariate[match(obs$link_id, direct$link_id)])

  # a reach that is not in the network
  expect_warning(
    unknown <- recipes::bake(prepared, new_data = data.frame(link_id = c(obs$link_id[1], "0.5"))),
    "not in the stream network"
  )
  expect_identical(is.na(unknown$within_4km_value), c(FALSE, TRUE))
  # the column of reaches is needed to bake
  expect_error(recipes::bake(prepared, new_data = data.frame(value = 1)))

  # arguments are checked when the step is added
  base <- recipes::recipe(value ~ ., data = surveys)
  expect_error(ihydro::step_autocovariate(base, value, input = fx$hydro), "range")
  expect_error(ihydro::step_autocovariate(base, value, input = list(), range = 1000), "ihydro")
  expect_error(ihydro::step_autocovariate(base, value, input = fx$hydro, range = 1000, direction = "left"), "direction")
})
