#' Autocovariate of a response, as a recipe step
#'
#' @description
#' `step_autocovariate()` adds to a [tidymodels](https://www.tidymodels.org/)
#' recipe a step that computes [autocovariate()]: for each row, the
#' distance-weighted mean of a response at the *other* reaches near its
#' reach.
#'
#' An autocovariate is built from the response, so held-out observations
#' must not enter it. As a recipe step it cannot leak: the observations are
#' taken from the data the recipe is prepared on (the analysis set of a
#' cross-validation fold, or the training set), and that is all it ever
#' uses.
#'
#' @details
#' - `prep()` keeps, for each reach of the training data, the total weight
#'   and the weighted sum of the response, and the prior (the mean of the
#'   reach means, unless `prior` is given).
#' - `bake()` computes the autocovariate of the reach of each row from what
#'   `prep()` kept. The response column of the data being baked is not
#'   read, and does not need to exist, so the step also works when
#'   predicting.
#'
#' A row of the training data gets its value from the other reaches of the
#' training data (its own reach is left out, see `include_self`), and a row
#' of new data from the reaches of the training data. With
#' `rsample`/`tune`, where the recipe is prepared again in every fold, each
#' fold's autocovariate comes from that fold's analysis set only.
#'
#' The column that identifies the reach (`id_col`) must be in the data given
#' to the recipe, but should not be a predictor: give it another role, e.g.
#' `recipes::update_role(link_id, new_role = "id")`. New data needs it too.
#' A row whose reach is not in the stream network gets `NA`.
#'
#' The new columns are named `<prefix>_<response>`. Several steps with
#' different neighbours (e.g. upstream and downstream) get different default
#' prefixes: `autocov`, `autocov_connected`, `autocov_upstream`,
#' `autocov_downstream`, with `_euclidean` added for straight-line distances.
#' Two steps that differ in `range` or `kernel` only need a `prefix` each.
#'
#' See [autocovariate()] for what is computed, the kernels, and which
#' reaches are neighbours.
#'
#' @param recipe A recipe.
#' @param ... The response to summarise: one or more selectors (see
#'   [recipes::selections]), usually the outcome, e.g. `value` or
#'   `recipes::all_outcomes()`. Numeric or logical columns.
#' @param input An `ihydro` object with pairwise distances, as for
#'   [autocovariate()]. The step keeps its path, and reads the distances
#'   when it is baked.
#' @param id_col Character, or `NULL` (default). The column that says which
#'   reach a row belongs to, as for [autocovariate()]: `"link_id"`, or a
#'   column of site IDs. With `NULL`, the site ID column of `input` if the
#'   data has it, otherwise `link_id`.
#' @param weights Character, or `NULL` (default). A column of the training
#'   data with the weight of each observation.
#' @inheritParams autocovariate
#' @param prefix Character, or `NULL` (default) for a prefix that names the
#'   neighbours (see Details). The start of the names of the new columns.
#' @param role The role of the new columns. Default `"predictor"`.
#' @param trained,donors,skip,id Arguments of every recipe step: whether the
#'   step has been prepared, what `prep()` kept, whether to skip the step
#'   when baking new data, and a unique ID. Leave them as they are.
#'
#' @return The recipe, with the step added.
#'
#' @seealso [autocovariate()], which this step calls. The article
#'   [Predictive modelling with random forests](https://p-schaefer.github.io/ihydro/articles/modelling.html)
#'   uses upstream and downstream autocovariates in a random forest.
#'
#' @examplesIf (interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")) && whitebox::check_whitebox_binary(silent = TRUE) && requireNamespace("recipes", quietly = TRUE)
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
#' sites <- as.data.frame(ex_data("sites_nc.shp"))[, c("site_id", "value")]
#' sites <- sites[sites$site_id != 30, ]
#' training <- sites[1:40, ]
#' held_out <- sites[41:58, ]
#'
#' suppressPackageStartupMessages(library(recipes))
#' rec <- recipe(value ~ ., data = training) |>
#'   update_role(site_id, new_role = "id") |>
#'   # what was measured upstream, and downstream, of each site
#'   step_autocovariate(value, input = hydro, range = 2000, direction = "upstream") |>
#'   step_autocovariate(value, input = hydro, range = 2000, direction = "downstream")
#'
#' # Prepared on the training sites: their autocovariates, each from the
#' # other training sites
#' prepared <- prep(rec, training = training)
#' bake(prepared, new_data = NULL)
#'
#' # The held-out sites, from the training sites. Their own response is not
#' # used: it can be left out
#' bake(prepared, new_data = held_out[, "site_id", drop = FALSE])
#'
#' @export
step_autocovariate <- function(
  recipe,
  ...,
  input,
  id_col = NULL,
  weights = NULL,
  distance = c("stream", "euclidean"),
  flow_connected = FALSE,
  direction = c("both", "upstream", "downstream"),
  kernel = c("exponential", "gaussian", "inverse"),
  range = NULL,
  max_distance = Inf,
  prior = NULL,
  prior_weight = 1,
  include_self = FALSE,
  prefix = NULL,
  role = "predictor",
  trained = FALSE,
  donors = NULL,
  skip = FALSE,
  id = recipes::rand_id("autocovariate")
) {
  rlang::check_installed("recipes", reason = "to use `step_autocovariate()`.")
  .check_ihydro(input)
  distance <- rlang::arg_match(distance)
  neighbours <- .neighbour_set(flow_connected, direction)
  if (!is.function(kernel)) {
    kernel <- rlang::arg_match(kernel)
  }
  .distance_kernel(kernel, range) # fails now, not when the recipe is prepared
  .check_number(max_distance, min = 0, exclusive = TRUE)
  .check_number(prior_weight, min = 0)
  if (!is.null(prior)) {
    .check_number(prior)
  }
  .check_flag(include_self)
  if (is.null(prefix)) {
    prefix <- .autocovariate_prefix(distance, neighbours)
  }

  recipes::add_step(
    recipe,
    .step_autocovariate_new(
      terms = rlang::enquos(...),
      input = input,
      id_col = id_col,
      weights = weights,
      distance = distance,
      neighbours = neighbours,
      kernel = kernel,
      range = range,
      max_distance = max_distance,
      prior = prior,
      prior_weight = prior_weight,
      include_self = include_self,
      prefix = prefix,
      role = role,
      trained = trained,
      donors = donors,
      skip = skip,
      id = id
    )
  )
}

#' @noRd
.step_autocovariate_new <- function(...) {
  recipes::step(subclass = "autocovariate", ...)
}

#' The start of the names of the columns a step adds
#' @noRd
.autocovariate_prefix <- function(distance, neighbours) {
  paste0(
    "autocov",
    switch(
      neighbours,
      all = "",
      flow_connected = "_connected",
      upstream = "_upstream",
      downstream = "_downstream"
    ),
    if (distance == "euclidean") "_euclidean"
  )
}

#' @exportS3Method recipes::prep
prep.step_autocovariate <- function(x, training, info = NULL, ...) {
  responses <- recipes::recipes_eval_select(x$terms, training, info)
  training <- .as_plain_data_frame(training)
  id_col <- .autocovariate_id_col(x$input, training, x$id_col)

  # what the step keeps: the observations by reach, and the prior
  donors <- lapply(responses, function(response) {
    by_reach <- .autocovariate_donors(x$input, training, response, x$weights, id_col)
    list(
      by_reach = by_reach,
      prior = if (is.null(x$prior)) .default_prior(by_reach) else x$prior
    )
  })
  names(donors) <- responses

  .step_autocovariate_new(
    terms = x$terms,
    input = x$input,
    id_col = id_col,
    weights = x$weights,
    distance = x$distance,
    neighbours = x$neighbours,
    kernel = x$kernel,
    range = x$range,
    max_distance = x$max_distance,
    prior = x$prior,
    prior_weight = x$prior_weight,
    include_self = x$include_self,
    prefix = x$prefix,
    role = x$role,
    trained = TRUE,
    donors = donors,
    skip = x$skip,
    id = x$id
  )
}

#' @exportS3Method recipes::bake
bake.step_autocovariate <- function(object, new_data, ...) {
  recipes::check_new_data(object$id_col, object, new_data)
  links <- .reach_of(object$input, new_data[[object$id_col]], object$id_col)
  if (anyNA(links)) {
    cli::cli_warn("{sum(is.na(links))} row{?s} {?is/are} at a reach that is not in the stream network: {?its/their} autocovariate is {.val {NA}}.")
  }

  kernel_weight <- .distance_kernel(object$kernel, object$range)
  for (response in names(object$donors)) {
    values <- .autocovariate_values(
      object$input,
      links = links,
      donors = object$donors[[response]]$by_reach,
      distance = object$distance,
      neighbours = object$neighbours,
      kernel_weight = kernel_weight,
      max_distance = object$max_distance,
      prior = object$donors[[response]]$prior,
      prior_weight = object$prior_weight,
      include_self = object$include_self
    )
    new_data[[paste0(object$prefix, "_", response)]] <- values$autocovariate
  }
  new_data
}

#' @export
print.step_autocovariate <- function(x, width = max(20, options()$width - 30), ...) {
  title <- paste0(
    "Autocovariate (",
    switch(
      x$neighbours,
      all = "all neighbours",
      flow_connected = "flow-connected neighbours",
      upstream = "upstream neighbours",
      downstream = "downstream neighbours"
    ),
    ", ",
    if (x$distance == "euclidean") "straight-line" else "in-stream",
    " distance) of "
  )
  recipes::print_step(names(x$donors), x$terms, x$trained, title, width)
  invisible(x)
}

#' @exportS3Method recipes::tidy
tidy.step_autocovariate <- function(x, ...) {
  if (isTRUE(x$trained)) {
    out <- tibble::tibble(
      terms = names(x$donors),
      column = paste0(x$prefix, "_", names(x$donors)),
      reaches = vapply(x$donors, function(d) nrow(d$by_reach), integer(1), USE.NAMES = FALSE),
      prior = vapply(x$donors, function(d) d$prior, numeric(1), USE.NAMES = FALSE)
    )
  } else {
    out <- tibble::tibble(
      terms = recipes::sel2char(x$terms),
      column = NA_character_,
      reaches = NA_integer_,
      prior = NA_real_
    )
  }
  out$id <- x$id
  out
}

#' @exportS3Method recipes::required_pkgs
required_pkgs.step_autocovariate <- function(x, ...) {
  "ihydro"
}
