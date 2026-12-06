#' Summarise a response at nearby reaches (an autocovariate)
#'
#' @description
#' For each target reach, computes the distance-weighted mean of a response
#' observed at *other* reaches, with nearer reaches counting more. Used as a
#' predictor, such an autocovariate (Augustin et al. 1996) lets a model
#' account for spatial autocorrelation along the stream network: a reach
#' tends to resemble the reaches near it.
#'
#' Distances are measured along the streams (from [generate_pdist()]) or in a
#' straight line. Nothing is written to the GeoPackage.
#'
#' @details
#' ## What is computed
#' With \eqn{y_s} the response of observation \eqn{s} (a row of `data`),
#' \eqn{w_s} its weight (1, or its value in the `weights` column),
#' \eqn{d_{ij}} the distance between target reach \eqn{i} and the reach
#' \eqn{j} the observation was made at, and \eqn{k()} the kernel, the
#' autocovariate of reach \eqn{i} is
#'
#' \deqn{A_i = \frac{\sum_{j \ne i} k(d_{ij}) \sum_{s \in j} w_s y_s + m \mu}{\sum_{j \ne i} k(d_{ij}) \sum_{s \in j} w_s + m}}
#'
#' where the sums are over the reaches within `max_distance` of reach
#' \eqn{i}, \eqn{\mu} is the `prior` and \eqn{m} the `prior_weight`.
#'
#' - **A reach's own observations are left out** (`include_self = FALSE`), so
#'   that the response of a reach does not predict itself.
#' - **Each observation counts**: a reach with five surveys weighs five times
#'   as much as a reach with one at the same distance. To count each reach
#'   once, give `data` one row per reach (with its mean response).
#' - **The prior** is the value of a reach with nothing near it. By default it
#'   is the mean, over the reaches in `data`, of the mean response of each
#'   reach. With `prior_weight = 1` it weighs as much as one observation at
#'   distance 0: a single distant observation barely moves the autocovariate
#'   from the prior, several near ones that agree move it most of the way to
#'   their value. With `prior_weight = 0` there is no prior, and a target
#'   with no observations in reach is `NA`.
#'
#' For a presence/absence response (0 or 1), the autocovariate is the share
#' of nearby surveys with a presence, between 0 and 1. For a response already
#' summarised by reach (e.g. the share of surveys with a presence), give the
#' number of surveys as `weights`.
#'
#' ## Kernels
#' With `range` \eqn{r}: `"exponential"` is \eqn{\exp(-d / r)}, `"gaussian"`
#' is \eqn{\exp(-(d / r)^2)}, and `"inverse"` is \eqn{1 / (1 + d / r)}. A
#' function is called with a numeric vector of distances and must return
#' weights that are not negative, e.g. `function(d) as.numeric(d <= 5000)`
#' for an unweighted mean of everything within 5 km.
#'
#' ## Distances and neighbours
#' Three arguments say how far apart two reaches are, and which reaches are
#' neighbours at all:
#' - `distance`: `"stream"` is the distance along the streams, from
#'   [generate_pdist()] (measured between the points its `position` argument
#'   chose); `"euclidean"` is the straight-line distance between the
#'   downstream ends of the reaches (the snapped sampling point, for a reach
#'   that ends at one).
#' - `flow_connected`: with `FALSE`, any reach is a neighbour: for
#'   `"stream"`, any reach of the same network (one that flows into the
#'   target, that the target flows into, or on a branch that meets it
#'   downstream), and for `"euclidean"`, any reach at all. With `TRUE`, only
#'   reaches that water flows between: those upstream or downstream of the
#'   target.
#' - `direction`: `"upstream"` keeps only the reaches upstream of the target
#'   (their water passes it), and `"downstream"` only those downstream of it.
#'   Both are flow-connected by definition, so `flow_connected` is then
#'   taken as `TRUE`.
#'
#' Unless `distance = "euclidean"` with all reaches as neighbours, the
#' pairwise distances of [generate_pdist()] are needed, which also say which
#' reaches are flow-connected. By default it computes them from the reaches
#' with a sampling point only, which covers targets and observations at
#' sampling points; for other target reaches, rerun it with
#' `pwise_all_links = TRUE`.
#'
#' ## Cross-validation and prediction
#' The autocovariate is built from the response, so it must be computed from
#' the data a model is allowed to see. Give the training observations as
#' `data` and all reaches as targets: training reaches get a value from the
#' other training reaches, held-out reaches from the training reaches, and
#' no held-out response is used. Inside cross-validation, do this again in
#' every fold. [step_autocovariate()] does this for you in a tidymodels
#' recipe. To predict at unsampled reaches, give all observations as `data`
#' and the reaches as `link_id`.
#'
#' An autocovariate can take over part of the effect of predictors that are
#' themselves spatially structured, and bias their coefficients (Dormann et
#' al. 2007). For models that estimate the spatial covariance instead, see
#' [ihydro_to_ssn()].
#'
#' @param input An `ihydro` object from [trace_flowpaths()] or
#'   [process_hydrology()], normally with pairwise distances
#'   ([generate_pdist()]; see Details).
#' @param data A data frame (or `sf` or `SpatVector` object) of observations:
#'   one row per observation, several rows per reach allowed. Rows with a
#'   missing response or ID are left out.
#' @param response Character. The column of `data` with the response: numeric
#'   or logical.
#' @param weights Character, or `NULL` (default) for a weight of 1. A column
#'   of `data` with the weight of each observation, e.g. the number of
#'   surveys behind a row.
#' @param id_col Character, or `NULL` (default). The column of `data` that
#'   says which reach a row belongs to: `"link_id"`, or a column of site IDs
#'   (values of the `site_id_col` given to [generate_vectors()]). With
#'   `NULL`, the site ID column of `input` if `data` has it, otherwise
#'   `link_id`.
#' @param sample_points Character vector of site IDs to compute the
#'   autocovariate for, or `NULL` (default).
#' @param link_id Character vector of link IDs to compute it for, or `NULL`
#'   (default). With both `NULL`, the targets are the reaches in `data`.
#' @param distance Character. How distance is measured: `"stream"`
#'   (default; along the streams) or `"euclidean"` (in a straight line).
#' @param flow_connected Logical. If `TRUE`, only reaches upstream or
#'   downstream of a target are its neighbours. If `FALSE` (default), reaches
#'   on other branches are too.
#' @param direction Character. `"both"` (default), or `"upstream"` or
#'   `"downstream"` for the flow-connected reaches on that side of the target
#'   only.
#' @param kernel Character or function. How the weight of a neighbour falls
#'   with distance: `"exponential"` (default), `"gaussian"`, `"inverse"`, or
#'   a function of distance. See Details.
#' @param range Numeric. The distance scale of the kernel, in the units of
#'   the distances (those of the CRS of the DEM, normally meters). Needed
#'   unless `kernel` is a function.
#' @param max_distance Numeric. Reaches further than this are not
#'   neighbours. Default `Inf`.
#' @param prior Numeric, or `NULL` (default) for the mean of the reach means
#'   in `data`. The value the autocovariate is shrunk towards.
#' @param prior_weight Numeric, 0 or more. The weight of `prior`, in the
#'   units of `weights`. Default 1 (one observation).
#' @param include_self Logical. If `TRUE`, the observations of a target
#'   reach itself count too, at distance 0. Default `FALSE`.
#'
#' @return A tibble with one row per target reach, in the order of the
#'   targets:
#'   - `link_id`, and the site ID column of `input` if it has one;
#'   - `autocovariate`: the autocovariate \eqn{A_i};
#'   - `n_neighbours`: the number of reaches with observations that entered
#'     it;
#'   - `neighbour_weight`: their total weight (the first term of the
#'     denominator above): how much information is behind the value, in
#'     observations at distance 0.
#'
#'   The prior is in the attribute `"prior"`.
#'
#' @references
#' Augustin, N. H., Mugglestone, M. A. and Buckland, S. T. (1996). An
#' autologistic model for the spatial distribution of wildlife. *Journal of
#' Applied Ecology* 33, 339-347.
#'
#' Dormann, C. F., McPherson, J. M., Araujo, M. B., et al. (2007). Methods to
#' account for spatial autocorrelation in the analysis of species
#' distributional data: a review. *Ecography* 30, 609-628.
#'
#' @seealso [step_autocovariate()] to compute it inside a tidymodels recipe,
#'   so that cross-validation folds cannot leak; [generate_pdist()] for the
#'   distances, and [ihydro_to_ssn()] for spatial stream network models.
#'   `vignette("pairwise-distances")` has a worked example.
#'
#' @examplesIf (interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")) && whitebox::check_whitebox_binary(silent = TRUE)
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   threshold = 500L,
#'   burn_streams = ex_data("streams.shp"),
#'   burn_depth = 5,
#'   depression_corr = "breach",
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250, # one site is further than this from a stream,
#'   break_on_noSnap = FALSE, # and is dropped with a warning
#'   pwise_dist = TRUE
#' )
#'
#' # A response measured at the sampling sites (the site that did not snap
#' # is not in the network)
#' sites <- as.data.frame(ex_data("sites_nc.shp"))
#' sites <- sites[sites$site_id != 30, ]
#' head(sites[, c("site_id", "value")])
#'
#' # What was measured at the other sites nearby, along the streams: weights
#' # fall to 37% at 2 km, and sites more than 10 km away do not count
#' nearby <- autocovariate(
#'   hydro,
#'   data = sites,
#'   response = "value",
#'   range = 2000,
#'   max_distance = 10000
#' )
#' nearby
#'
#' # Only sites that water flows to or from, not those on other branches
#' autocovariate(
#'   hydro,
#'   data = sites,
#'   response = "value",
#'   range = 2000,
#'   flow_connected = TRUE
#' )
#'
#' # Only what was measured upstream of each site
#' autocovariate(
#'   hydro,
#'   data = sites,
#'   response = "value",
#'   range = 2000,
#'   direction = "upstream"
#' )
#'
#' # In a straight line, with the unweighted mean of everything within 3 km
#' autocovariate(
#'   hydro,
#'   data = sites,
#'   response = "value",
#'   distance = "euclidean",
#'   kernel = function(d) as.numeric(d <= 3000)
#' )
#'
#' # For a model: from the training sites only, for all sites. The held-out
#' # sites get a value, but their own response is never used.
#' training <- sites[1:40, ]
#' autocovariate(
#'   hydro,
#'   data = training,
#'   response = "value",
#'   range = 2000,
#'   sample_points = sites$site_id
#' )
#'
#' @export
autocovariate <- function(
  input,
  data,
  response,
  weights = NULL,
  id_col = NULL,
  sample_points = NULL,
  link_id = NULL,
  distance = c("stream", "euclidean"),
  flow_connected = FALSE,
  direction = c("both", "upstream", "downstream"),
  kernel = c("exponential", "gaussian", "inverse"),
  range = NULL,
  max_distance = Inf,
  prior = NULL,
  prior_weight = 1,
  include_self = FALSE
) {
  .check_ihydro(input)
  distance <- rlang::arg_match(distance)
  neighbours <- .neighbour_set(flow_connected, direction)
  kernel_weight <- .distance_kernel(kernel, range)
  .check_number(max_distance, min = 0, exclusive = TRUE)
  .check_number(prior_weight, min = 0)
  if (!is.null(prior)) {
    .check_number(prior)
  }
  .check_flag(include_self)

  data <- .as_plain_data_frame(data)
  id_col <- .autocovariate_id_col(input, data, id_col)
  donors <- .autocovariate_donors(input, data, response, weights, id_col)
  targets <- if (is.null(sample_points) && is.null(link_id)) {
    .resolve_targets(input, link_id = donors$link_id)
  } else {
    .resolve_targets(input, sample_points = sample_points, link_id = link_id)
  }
  if (is.null(prior)) {
    prior <- .default_prior(donors)
  }

  values <- .autocovariate_values(
    input,
    links = targets$link_id,
    donors = donors,
    distance = distance,
    neighbours = neighbours,
    kernel_weight = kernel_weight,
    max_distance = max_distance,
    prior = prior,
    prior_weight = prior_weight,
    include_self = include_self
  )
  out <- dplyr::bind_cols(tibble::as_tibble(targets), values)
  attr(out, "prior") <- prior
  out
}

#' The autocovariate of a set of reaches, from the observations by reach
#'
#' Shared by [autocovariate()] and [step_autocovariate()].
#'
#' @param links Link IDs (text) of the reaches to compute it for. A reach
#'   may be repeated; `NA` gives a row of `NA`.
#' @param donors Tibble from `.autocovariate_donors()`.
#' @param neighbours Which reaches are neighbours, from `.neighbour_set()`.
#' @param kernel_weight Function from `.distance_kernel()`.
#' @inheritParams autocovariate
#' @return A tibble with one row per element of `links`: `autocovariate`,
#'   `n_neighbours`, `neighbour_weight`.
#' @noRd
.autocovariate_values <- function(
  input,
  links,
  donors,
  distance,
  neighbours,
  kernel_weight,
  max_distance,
  prior,
  prior_weight,
  include_self,
  call = rlang::caller_env()
) {
  targets <- unique(links[!is.na(links)])
  sums <- if (distance == "euclidean" && neighbours == "all") {
    # every pair of reaches: no table of pairs is needed, or made
    .euclidean_neighbour_sums(
      input,
      targets = targets,
      donors = donors,
      kernel_weight = kernel_weight,
      max_distance = max_distance,
      include_self = include_self,
      call = call
    )
  } else {
    pairs <- .stream_neighbour_pairs(
      input,
      targets = targets,
      donors = donors$link_id,
      neighbours = neighbours,
      include_self = include_self,
      call = call
    )
    if (distance == "euclidean") {
      pairs$distance <- .euclidean_distance(input, pairs$target, pairs$donor, call = call)
    }
    pairs <- pairs[pairs$distance <= max_distance, , drop = FALSE]
    .neighbour_sums(pairs, targets, donors, kernel_weight)
  }
  values <- tibble::tibble(
    autocovariate = .shrink_to_prior(sums, prior, prior_weight),
    n_neighbours = sums$n_neighbours,
    neighbour_weight = sums$weight
  )
  values[match(links, targets), ]
}

#' The value of a reach with nothing near it: the mean of the reach means
#' @noRd
.default_prior <- function(donors) {
  mean(donors$weighted_sum / donors$weight)
}

#' Which reaches are neighbours of a target
#'
#' @inheritParams autocovariate
#' @return `"all"`, `"flow_connected"`, `"upstream"` or `"downstream"`.
#' @noRd
.neighbour_set <- function(
  flow_connected,
  direction,
  call = rlang::caller_env()
) {
  .check_flag(flow_connected, call = call)
  direction <- rlang::arg_match(
    direction,
    c("both", "upstream", "downstream"),
    error_call = call
  )
  if (direction != "both") {
    direction
  } else if (isTRUE(flow_connected)) {
    "flow_connected"
  } else {
    "all"
  }
}

# ── The observations, by reach ────────────────────────────────────────────────

#' A data frame without geometry
#' @noRd
.as_plain_data_frame <- function(data, call = rlang::caller_env()) {
  if (inherits(data, "SpatVector")) {
    data <- terra::as.data.frame(data)
  }
  if (inherits(data, "sf")) {
    data <- sf::st_drop_geometry(data)
  }
  if (!is.data.frame(data)) {
    cli::cli_abort(
      "{.arg data} must be a data frame, not {.obj_type_friendly {data}}.",
      call = call
    )
  }
  data
}

#' The column of `data` that says which reach a row belongs to
#'
#' @inheritParams autocovariate
#' @return `id_col`, or its default: the site ID column of `input` if `data`
#'   has it, otherwise `"link_id"`.
#' @noRd
.autocovariate_id_col <- function(input, data, id_col, call = rlang::caller_env()) {
  if (!is.null(id_col)) {
    .check_column(data, id_col, "id_col", call = call)
    return(id_col)
  }
  site_id_col <- .site_id_col_or_na(input)
  if (!is.na(site_id_col) && site_id_col %in% names(data)) {
    return(site_id_col)
  }
  if ("link_id" %in% names(data)) {
    return("link_id")
  }
  accepted <- c("link_id", if (!is.na(site_id_col)) site_id_col)
  cli::cli_abort(
    c(
      "{.arg data} has no column that says which reach a row belongs to.",
      "i" = "It needs a column {.or {.val {accepted}}}, or name the column with {.arg id_col}."
    ),
    call = call
  )
}

#' The name of the site ID column of a network, or `NA` without sites
#' @noRd
.site_id_col_or_na <- function(input) {
  site_id_col <- read_ihydro(input, "site_id_col")$site_id_col
  if (length(site_id_col) == 1L && !is.na(site_id_col)) {
    site_id_col
  } else {
    NA_character_
  }
}

#' The reach (link ID) of each ID
#'
#' @param id Link IDs (when `id_col` is `"link_id"`) or site IDs.
#' @return Link IDs as text, `NA` for an ID that is not in the network.
#' @noRd
.reach_of <- function(input, id, id_col, call = rlang::caller_env()) {
  id <- .link_id_chr(id)
  site_id_col <- .site_id_col_or_na(input)
  links <- .read_link_attrs(
    input,
    if (is.na(site_id_col)) "link_id" else site_id_col
  )
  if (id_col == "link_id") {
    return(links$link_id[match(id, links$link_id)])
  }
  if (is.na(site_id_col)) {
    cli::cli_abort(
      c(
        "{.arg input} has no sampling points, so {.arg id_col} cannot be a column of site IDs.",
        "i" = "Identify the reaches by {.val link_id}."
      ),
      call = call
    )
  }
  links$link_id[match(id, links[[site_id_col]])]
}

#' Total weight and weighted sum of the response of each observed reach
#'
#' @inheritParams autocovariate
#' @param data A data frame.
#' @param id_col The column of `data` with the link or site IDs.
#' @return A tibble with one row per reach of `data` that is in the network:
#'   `link_id`, `weight` (the sum of the weights of its observations) and
#'   `weighted_sum` (of their response).
#' @noRd
.autocovariate_donors <- function(
  input,
  data,
  response,
  weights,
  id_col,
  call = rlang::caller_env()
) {
  .check_column(data, response, "response", call = call)
  if (!is.null(weights)) {
    .check_column(data, weights, "weights", call = call)
  }
  id <- .link_id_chr(data[[id_col]])
  reach <- .reach_of(input, id, id_col, call = call)

  y <- data[[response]]
  if (!is.numeric(y) && !is.logical(y)) {
    cli::cli_abort(
      "The {.arg response} column {.val {response}} must be numeric or logical, not {.obj_type_friendly {y}}.",
      call = call
    )
  }
  y <- as.numeric(y)
  w <- if (is.null(weights)) rep(1, length(y)) else data[[weights]]
  if (!is.numeric(w) || any(w < 0, na.rm = TRUE)) {
    cli::cli_abort(
      "The {.arg weights} column {.val {weights}} must be numeric and not negative.",
      call = call
    )
  }

  unknown <- unique(id[is.na(reach) & !is.na(id)])
  if (length(unknown) > 0L) {
    cli::cli_warn(
      c(
        "{length(unknown)} reach{?es} of {.arg data} {?is/are} not in the stream network, and {?is/are} left out.",
        "x" = "{.arg {id_col}}: {.val {utils::head(unknown, 10)}}{if (length(unknown) > 10L) ', ...'}"
      ),
      call = call
    )
  }
  usable <- !is.na(reach) & !is.na(y) & !is.na(w) & w > 0
  if (!any(usable)) {
    cli::cli_abort(
      "No row of {.arg data} has a response, a positive weight and a reach of the stream network.",
      call = call
    )
  }

  tibble::tibble(
    link_id = reach[usable],
    weight = w[usable],
    weighted_sum = (w * y)[usable]
  ) |>
    dplyr::group_by(link_id) |>
    dplyr::summarise(weight = sum(weight), weighted_sum = sum(weighted_sum))
}

# ── Neighbours along the streams ──────────────────────────────────────────────

#' The neighbouring pairs of targets and observed reaches, with their
#' distance along the streams
#'
#' @param targets,donors Link IDs (text, without repeats) of the target
#'   reaches and of the reaches with observations.
#' @param neighbours Which reaches are neighbours, from `.neighbour_set()`.
#' @inheritParams autocovariate
#' @return A data frame of the neighbouring pairs: `target`, `donor`,
#'   `distance`.
#' @noRd
.stream_neighbour_pairs <- function(
  input,
  targets,
  donors,
  neighbours,
  include_self,
  call = rlang::caller_env()
) {
  tables <- ihydro_layers(input)$layer_name
  if (!"fcon_pwise_dist" %in% tables) {
    cli::cli_abort(
      c(
        "{.arg input} has no pairwise distances, which also say which reaches are flow-connected.",
        "i" = "Run {.fn generate_pdist} first."
      ),
      call = call
    )
  }
  unconnected_too <- neighbours == "all"
  if (unconnected_too && !"funcon_pwise_dist" %in% tables) {
    cli::cli_abort(
      c(
        "{.arg input} has no distances between flow-unconnected reaches.",
        "i" = "Rerun {.fn generate_pdist}, or use {.code flow_connected = TRUE}."
      ),
      call = call
    )
  }

  # read only: nothing is written to the GeoPackage, and several processes
  # (the folds of a cross-validation) can do this at once
  con <- DBI::dbConnect(RSQLite::SQLite(), input$outfile, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(con), add = TRUE)

  # what is upstream of a target is stored with the observed reaches; the
  # rest needs the distances from the target too
  .check_distances_measured(
    con,
    if (neighbours == "upstream") donors else union(targets, donors),
    call = call
  )

  # the IDs go in temporary tables, which are not part of the GeoPackage
  DBI::dbWriteTable(con, "autocovariate_targets", data.frame(link_id = targets), temporary = TRUE)
  DBI::dbWriteTable(con, "autocovariate_donors", data.frame(link_id = donors), temporary = TRUE)
  pairs_from <- function(table, length_column, target_is, donor_is) {
    DBI::dbGetQuery(con, paste0(
      "SELECT p.", target_is, " AS target, p.", donor_is, " AS donor, ",
      "p.", length_column, " AS distance ",
      "FROM ", table, " AS p ",
      "JOIN temp.autocovariate_targets AS t ON p.", target_is, " = t.link_id ",
      "JOIN temp.autocovariate_donors AS d ON p.", donor_is, " = d.link_id ",
      "WHERE p.origin <> p.destination"
    ))
  }

  # In the flow-connected table, the origin is upstream of the destination
  pairs <- list(
    if (neighbours != "downstream") {
      pairs_from("fcon_pwise_dist", "directed_path_length", target_is = "destination", donor_is = "origin")
    },
    if (neighbours != "upstream") {
      pairs_from("fcon_pwise_dist", "directed_path_length", target_is = "origin", donor_is = "destination")
    },
    # the flow-unconnected table has every pair in both orders
    if (unconnected_too) {
      pairs_from("funcon_pwise_dist", "undirected_path_length", target_is = "origin", donor_is = "destination")
    },
    if (include_self) {
      own <- intersect(targets, donors)
      data.frame(target = own, donor = own, distance = rep(0, length(own)))
    }
  )
  pairs <- lapply(pairs[lengths(pairs) > 0L], function(p) {
    p$target <- .link_id_chr(p$target)
    p$donor <- .link_id_chr(p$donor)
    p
  })
  no_pairs <- data.frame(
    target = character(0),
    donor = character(0),
    distance = numeric(0)
  )
  dplyr::bind_rows(c(list(no_pairs), pairs))
}

#' Kernel-weighted sums of the observations around each target
#'
#' @param pairs Data frame of neighbouring pairs: `target`, `donor`,
#'   `distance`.
#' @param targets Link IDs of the targets, without repeats.
#' @param donors Tibble from `.autocovariate_donors()`.
#' @param kernel_weight Function from `.distance_kernel()`.
#' @return A data frame with one row per target, in their order: `weight`
#'   (the kernel-weighted sum of the weights of the observations around it),
#'   `weighted_sum` (of their response) and `n_neighbours` (the number of
#'   reaches with a positive kernel weight).
#' @noRd
.neighbour_sums <- function(pairs, targets, donors, kernel_weight) {
  of_donor <- match(pairs$donor, donors$link_id)
  k <- kernel_weight(pairs$distance)
  sums <- rowsum(
    cbind(
      weight = k * donors$weight[of_donor],
      weighted_sum = k * donors$weighted_sum[of_donor],
      n_neighbours = as.numeric(k > 0)
    ),
    group = pairs$target
  )
  # a target without neighbours has no row
  sums <- sums[match(targets, rownames(sums)), , drop = FALSE]
  sums[is.na(sums)] <- 0
  data.frame(
    weight = unname(sums[, "weight"]),
    weighted_sum = unname(sums[, "weighted_sum"]),
    n_neighbours = as.integer(sums[, "n_neighbours"])
  )
}

# ── Neighbours in a straight line ─────────────────────────────────────────────

#' Kernel-weighted sums of the observations around each target, by
#' straight-line distance
#'
#' The distances of all pairs are never held at once: the targets are taken
#' `block_size` at a time.
#'
#' @inheritParams .neighbour_sums
#' @inheritParams autocovariate
#' @return As `.neighbour_sums()`.
#' @noRd
.euclidean_neighbour_sums <- function(
  input,
  targets,
  donors,
  kernel_weight,
  max_distance,
  include_self,
  block_size = 1000L,
  call = rlang::caller_env()
) {
  at_target <- .reach_coordinates(input, targets, call = call)
  at_donor <- .reach_coordinates(input, donors$link_id, call = call)

  blocks <- split(seq_along(targets), ceiling(seq_along(targets) / block_size))
  sums <- lapply(blocks, function(i) {
    d <- sqrt(
      outer(at_target[i, 1], at_donor[, 1], "-")^2 +
        outer(at_target[i, 2], at_donor[, 2], "-")^2
    )
    k <- matrix(kernel_weight(as.vector(d)), nrow = nrow(d))
    k[d > max_distance] <- 0
    if (!include_self) {
      k[outer(targets[i], donors$link_id, "==")] <- 0
    }
    data.frame(
      weight = as.vector(k %*% donors$weight),
      weighted_sum = as.vector(k %*% donors$weighted_sum),
      n_neighbours = as.integer(rowSums(k > 0))
    )
  })
  no_targets <- data.frame(
    weight = numeric(0),
    weighted_sum = numeric(0),
    n_neighbours = integer(0)
  )
  dplyr::bind_rows(c(list(no_targets), unname(sums)))
}

#' Coordinates of the downstream end of reaches
#'
#' @param links Link IDs (text).
#' @return A two-column matrix, one row per element of `links`.
#' @noRd
.reach_coordinates <- function(input, links, call = rlang::caller_env()) {
  outlets <- read_ihydro(input, "stream_links")
  if (isTRUE(sf::st_is_longlat(outlets))) {
    cli::cli_abort(
      "Straight-line distances need a projected CRS, and the CRS of {.arg input} is geographic.",
      call = call
    )
  }
  xy <- sf::st_coordinates(outlets)[, 1:2, drop = FALSE]
  xy[match(links, outlets$link_id), , drop = FALSE]
}

#' Straight-line distance between pairs of reaches
#'
#' @param from,to Link IDs (text) of the two reaches of each pair.
#' @return Numeric vector, one distance per pair.
#' @noRd
.euclidean_distance <- function(input, from, to, call = rlang::caller_env()) {
  links <- unique(c(from, to))
  xy <- .reach_coordinates(input, links, call = call)
  a <- xy[match(from, links), , drop = FALSE]
  b <- xy[match(to, links), , drop = FALSE]
  sqrt((a[, 1] - b[, 1])^2 + (a[, 2] - b[, 2])^2)
}

# ── Kernel and prior ──────────────────────────────────────────────────────────

#' The weight of a neighbour as a function of its distance
#'
#' @inheritParams autocovariate
#' @return A function of a numeric vector of distances, returning weights
#'   that are finite and not negative.
#' @noRd
.distance_kernel <- function(kernel, range, call = rlang::caller_env()) {
  if (is.function(kernel)) {
    return(function(d) {
      k <- kernel(d)
      if (!is.numeric(k) || length(k) != length(d) || any(!is.finite(k)) || any(k < 0)) {
        cli::cli_abort(
          "The {.arg kernel} function must return one finite weight, 0 or more, for each distance.",
          call = call
        )
      }
      k
    })
  }
  kernel <- rlang::arg_match(
    kernel,
    c("exponential", "gaussian", "inverse"),
    error_call = call
  )
  if (is.null(range)) {
    cli::cli_abort(
      c(
        "{.arg range} is needed: the distance scale of the {.val {kernel}} kernel.",
        "i" = "E.g. {.code range = 2000} for weights that fall to {if (kernel == 'inverse') '50' else '37'}% at 2 km."
      ),
      call = call
    )
  }
  .check_number(range, min = 0, exclusive = TRUE, call = call)
  switch(
    kernel,
    exponential = function(d) exp(-d / range),
    gaussian = function(d) exp(-(d / range)^2),
    inverse = function(d) 1 / (1 + d / range)
  )
}

#' The weighted mean of the neighbours, shrunk towards the prior
#'
#' @param sums Data frame from `.neighbour_sums()`.
#' @inheritParams autocovariate
#' @return Numeric vector, one value per target; `NA` for a target without
#'   neighbours when `prior_weight` is 0.
#' @noRd
.shrink_to_prior <- function(sums, prior, prior_weight) {
  total_weight <- sums$weight + prior_weight
  value <- (sums$weighted_sum + prior_weight * prior) / total_weight
  value[total_weight == 0] <- NA_real_
  value
}

# ── Argument checks ───────────────────────────────────────────────────────────

#' Check that an argument is a single number
#' @noRd
.check_number <- function(
  x,
  min = -Inf,
  exclusive = FALSE,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  ok <- is.numeric(x) &&
    length(x) == 1L &&
    !is.na(x) &&
    if (exclusive) x > min else x >= min
  if (!ok) {
    bound <- if (is.finite(min)) {
      paste0(if (exclusive) " greater than " else " of at least ", min)
    } else {
      ""
    }
    cli::cli_abort("{.arg {arg}} must be a single number{bound}.", call = call)
  }
  invisible(x)
}

#' Check that an argument names a column of `data`
#' @noRd
.check_column <- function(data, column, arg, call = rlang::caller_env()) {
  if (!is.character(column) || length(column) != 1L || is.na(column)) {
    cli::cli_abort(
      "{.arg {arg}} must be the name of a column of {.arg data}.",
      call = call
    )
  }
  if (!column %in% names(data)) {
    cli::cli_abort(
      "{.arg data} has no column {.val {column}} ({.arg {arg}}).",
      call = call
    )
  }
  invisible(column)
}
