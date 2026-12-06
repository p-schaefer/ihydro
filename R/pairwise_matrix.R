#' Matrices of distance or dissimilarity between reaches
#'
#' @description
#' Turns the pairwise tables of [generate_pdist()] into square matrices
#' between reaches: one matrix for each stream network, as in spatial stream
#' network (SSN) models. Use them to group sites for spatial
#' cross-validation, or wherever a distance matrix is asked for (clustering,
#' ordination, Mantel tests).
#'
#' Reaches of different networks (that do not drain to a common outlet on
#' the DEM) have no distance along the streams, so they are never in one
#' matrix. [combine_networks()] puts the matrices of all networks into one,
#' with a value of your choice between networks.
#'
#' @details
#' ## Measures
#' Every measure is a dissimilarity: 0 on the diagonal, and larger for
#' reaches that are less alike.
#' - `"stream"`: the distance along the streams, whether one reach flows
#'   into the other or they are on branches that meet downstream.
#' - `"flow_connected"`: the same distance for pairs where one reach is
#'   upstream of the other, and `NA` for pairs on different branches.
#' - `"euclidean"`: the straight-line distance between the downstream ends
#'   of the reaches (the snapped sampling point, for a reach that ends at
#'   one).
#' - `"shared_catchment"`: 1 minus the proportion of catchment the two
#'   reaches share (the catchment area of the upstream reach as a proportion
#'   of that of the downstream reach). It is 1 for pairs on different
#'   branches, which share no catchment. `1 - m` gives the proportions back.
#' - `"tail_up"`: 1 minus \eqn{\sqrt{s} \exp(-d / r)}, with \eqn{s} the
#'   shared proportion of catchment, \eqn{d} the distance along the streams
#'   and \eqn{r} the `range`. This is the weight two flow-connected sites
#'   have in an exponential tail-up model of a spatial stream network (Ver
#'   Hoef and Peterson 2010): sites are alike when they are close *and* most
#'   of the water of the lower one has passed the upper one. It is 1 for
#'   pairs on different branches.
#'
#' Distances are in the units of the CRS of the DEM (normally meters), and
#' are measured between the points the `position` argument of
#' [generate_pdist()] chose.
#'
#' ## Reaches
#' By default the matrices are between the reaches that end at a sampling
#' point, which is what [generate_pdist()] computes distances for by
#' default. For other reaches (`link_id`, or `all_reaches = TRUE`), it must
#' have been run with `pwise_all_links = TRUE`, unless the measure is
#' `"euclidean"`. A matrix between \eqn{n} reaches holds \eqn{n^2} numbers:
#' 10,000 reaches of one network need about 800 MB.
#'
#' ## Spatial cross-validation
#' Sites near each other on the network are alike, so a model tested on
#' sites that sit among its training sites looks better than it will be
#' where there are no data. Folds of neighbouring sites test the second
#' case: cluster the sites on their distances, and keep each cluster
#' together in one fold (e.g. with `rsample::group_vfold_cv()`). See the
#' examples.
#'
#' @param input An `ihydro` object from [trace_flowpaths()] or
#'   [process_hydrology()], with pairwise distances ([generate_pdist()])
#'   unless `measure = "euclidean"`.
#' @param sample_points Character vector of site IDs, or `NULL` (default).
#' @param link_id Character vector of link IDs, or `NULL` (default). With
#'   both `NULL`, the reaches are those with a sampling point (or all, with
#'   `all_reaches = TRUE`).
#' @param all_reaches Logical. If `TRUE`, the matrices are between all
#'   reaches of the network. Default `FALSE`.
#' @param measure Character. `"stream"` (default), `"flow_connected"`,
#'   `"euclidean"`, `"shared_catchment"` or `"tail_up"`. See Details.
#' @param range Numeric. The distance scale of `measure = "tail_up"`, in
#'   the units of the distances. Not used by the other measures.
#' @param by_network Logical. If `TRUE` (default), one matrix per network.
#'   `FALSE` gives a single matrix of all reaches, and is possible for
#'   `measure = "euclidean"` only: the other measures do not exist between
#'   networks (see [combine_networks()]).
#'
#' @return A named list of square numeric matrices, one for each network
#'   that has a reach asked for, in the order the networks first appear.
#'   The name of a matrix is the `link_id` of the outlet of its network (the
#'   reach without a downstream reach), and its row and column names are
#'   the `link_id`s of the reaches, in the order asked for. A network with a
#'   single reach has a 1 x 1 matrix. With `by_network = FALSE`, one matrix.
#'
#' @references
#' Ver Hoef, J. M. and Peterson, E. E. (2010). A moving average approach
#' for spatial statistical models of stream networks. *Journal of the
#' American Statistical Association* 105, 6-18.
#'
#' @seealso [combine_networks()] for one matrix of all networks;
#'   [generate_pdist()] for the tables the matrices are read from;
#'   [autocovariate()] for a predictor made from the same distances, and
#'   [ihydro_to_ssn()] for spatial stream network models.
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
#' # Distances along the streams between the sampled reaches: one matrix for
#' # each network, named after the outlet of the network
#' distances <- pairwise_matrix(hydro)
#' sapply(distances, dim)
#' round(distances[[1]][1:4, 1:4])
#'
#' # Between flow-connected sites only: NA for sites on different branches.
#' # Shown for one site and some of the sites up- or downstream of it
#' flow_connected <- pairwise_matrix(hydro, measure = "flow_connected")[[1]]
#' along_the_flow <- head(which(!is.na(flow_connected[1, ])), 5)
#' round(flow_connected[along_the_flow, along_the_flow])
#'
#' # The share of catchment that two sites do not have in common: 1 on
#' # different branches
#' shared <- pairwise_matrix(hydro, measure = "shared_catchment")[[1]]
#' round(shared[along_the_flow, along_the_flow], 2)
#'
#' # Groups of neighbouring sites, for spatial cross-validation. Sites of
#' # different networks have no distance along the streams: here they are
#' # put twice as far apart as any two sites of one network, so that a
#' # group never spans two networks.
#' far_apart <- 2 * max(unlist(distances))
#' all_sites <- combine_networks(distances, between = far_apart)
#' groups <- cutree(hclust(as.dist(all_sites)), k = 5)
#' table(groups)
#'
#' # Each group is then kept together in one fold, e.g. with
#' # rsample::group_vfold_cv(data, group = group), after
#' # data$group <- groups[data$link_id]
#'
#' @export
pairwise_matrix <- function(
  input,
  sample_points = NULL,
  link_id = NULL,
  all_reaches = FALSE,
  measure = c("stream", "flow_connected", "euclidean", "shared_catchment", "tail_up"),
  range = NULL,
  by_network = TRUE
) {
  .check_ihydro(input)
  measure <- rlang::arg_match(measure)
  .check_flag(all_reaches)
  .check_flag(by_network)
  if (measure == "tail_up") {
    if (is.null(range)) {
      cli::cli_abort(c(
        "{.arg range} is needed for {.code measure = \"tail_up\"}: its distance scale.",
        "i" = "E.g. {.code range = 2000} for a similarity that falls to 37% at 2 km."
      ))
    }
    .check_number(range, min = 0, exclusive = TRUE)
  }
  if (!by_network && measure != "euclidean") {
    cli::cli_abort(c(
      "{.code by_network = FALSE} is for {.code measure = \"euclidean\"} only.",
      "i" = "Reaches of different networks have no {.val {measure}} measure between them. Use {.fn combine_networks} to put the matrices in one, with a value of your choice between networks."
    ))
  }

  reaches <- .matrix_reaches(input, sample_points, link_id, all_reaches)
  if (length(reaches) > 5000L) {
    cli::cli_warn("Matrices between {length(reaches)} reaches can need up to {round(length(reaches)^2 * 8 / 1024^3, 1)} GB of memory.")
  }

  if (measure == "euclidean") {
    xy <- .reach_coordinates(input, reaches)
    between <- function(of) {
      m <- as.matrix(stats::dist(xy[of, , drop = FALSE]))
      dimnames(m) <- list(reaches[of], reaches[of])
      m
    }
    if (!by_network) {
      return(between(seq_along(reaches)))
    }
  } else {
    pairs <- .pairwise_table(input, reaches)
    pairs$value <- .pairwise_measure(pairs, measure, range)
    not_connected <- switch(measure, stream = NA_real_, flow_connected = NA_real_, 1)
    between <- function(of) {
      .square_matrix(reaches[of], pairs, fill = not_connected)
    }
  }

  network <- .reach_networks(input)[reaches]
  networks <- unique(network)
  matrices <- lapply(networks, function(outlet) between(which(network == outlet)))
  names(matrices) <- networks
  matrices
}

#' Put the matrices of several networks in one
#'
#' @description
#' [pairwise_matrix()] returns one matrix for each stream network, because
#' reaches of different networks have no distance along the streams.
#' `combine_networks()` joins them into a single matrix, and puts the value
#' you give between reaches of different networks.
#'
#' Which value is right depends on what the matrix is for:
#' - `Inf`, for "never neighbours", where infinite distances are understood;
#' - a number larger than every distance within a network, for methods that
#'   need finite values, such as [stats::hclust()]: the networks are then
#'   the last to be merged, and a cut into at least as many clusters as
#'   there are networks never puts two networks in one cluster;
#' - 1 for `measure = "shared_catchment"` and `"tail_up"`, which are 1 for
#'   reaches that share no water;
#' - `NA`, to leave them out.
#'
#' @param x A list of square matrices with row and column names, from
#'   [pairwise_matrix()].
#' @param between A single number, `Inf` or `NA`: the value between reaches
#'   of different networks. It has no default.
#'
#' @return A square numeric matrix between all reaches of `x`, in the order
#'   of the networks and of the reaches in them.
#'
#' @seealso [pairwise_matrix()].
#'
#' @examples
#' # Two networks, of three and two reaches
#' networks <- list(
#'   "1" = matrix(
#'     c(0, 100, 250, 100, 0, 150, 250, 150, 0),
#'     nrow = 3,
#'     dimnames = list(c("1", "2", "3"), c("1", "2", "3"))
#'   ),
#'   "7" = matrix(
#'     c(0, 400, 400, 0),
#'     nrow = 2,
#'     dimnames = list(c("7", "8"), c("7", "8"))
#'   )
#' )
#' combine_networks(networks, between = Inf)
#'
#' # further apart than any two reaches of a network, but finite
#' combine_networks(networks, between = 2 * max(unlist(networks)))
#'
#' @export
combine_networks <- function(x, between) {
  if (missing(between)) {
    cli::cli_abort(c(
      "{.arg between} is needed: the value between reaches of different networks.",
      "i" = "E.g. {.code Inf}, a number larger than every distance within a network, or {.code NA}."
    ))
  }
  if (length(between) != 1L || !(is.numeric(between) || is.na(between))) {
    cli::cli_abort("{.arg between} must be a single number, {.code Inf} or {.code NA}.")
  }
  is_named_square <- function(m) {
    is.matrix(m) &&
      is.numeric(m) &&
      nrow(m) == ncol(m) &&
      !is.null(rownames(m)) &&
      identical(rownames(m), colnames(m))
  }
  if (!is.list(x) || !all(vapply(x, is_named_square, logical(1)))) {
    cli::cli_abort("{.arg x} must be a list of square numeric matrices with row and column names, as from {.fn pairwise_matrix}.")
  }
  reaches <- unlist(lapply(x, rownames), use.names = FALSE)
  if (anyDuplicated(reaches) > 0L) {
    cli::cli_abort("A reach is in more than one matrix of {.arg x}.")
  }

  combined <- matrix(
    as.numeric(between),
    nrow = length(reaches),
    ncol = length(reaches),
    dimnames = list(reaches, reaches)
  )
  for (m in x) {
    combined[rownames(m), colnames(m)] <- m
  }
  combined
}

# ── Reaches and networks ──────────────────────────────────────────────────────

#' The reaches a matrix is asked for
#'
#' @inheritParams pairwise_matrix
#' @return Link IDs (text), without repeats.
#' @noRd
.matrix_reaches <- function(
  input,
  sample_points,
  link_id,
  all_reaches,
  call = rlang::caller_env()
) {
  named <- !is.null(sample_points) || !is.null(link_id)
  if (named && all_reaches) {
    cli::cli_abort(
      "Give {.arg sample_points} or {.arg link_id}, or {.code all_reaches = TRUE}, not both.",
      call = call
    )
  }
  if (named) {
    found <- .resolve_targets(input, sample_points = sample_points, link_id = link_id)
    # in the order asked for: the sites first, then the links
    site_id_col <- .site_id_col_or_na(input)
    asked_as_site <- if (is.na(site_id_col)) {
      rep(NA_integer_, nrow(found))
    } else {
      match(found[[site_id_col]], .link_id_chr(sample_points))
    }
    asked_as_link <- length(sample_points) + match(found$link_id, .link_id_chr(link_id))
    return(found$link_id[order(pmin(asked_as_site, asked_as_link, na.rm = TRUE))])
  }
  everything <- .resolve_targets(input)
  if (all_reaches) {
    return(everything$link_id)
  }
  site_id_col <- .site_id_col_or_na(input)
  if (is.na(site_id_col)) {
    cli::cli_abort(
      c(
        "{.arg input} has no sampling points to make matrices between.",
        "i" = "Name the reaches with {.arg link_id}, or use {.code all_reaches = TRUE}."
      ),
      call = call
    )
  }
  everything$link_id[!is.na(everything[[site_id_col]])]
}

#' The network of every reach
#'
#' A network is the set of reaches that drain to one outlet: a reach without
#' a downstream reach.
#'
#' @param input An `ihydro` object with flow paths.
#' @return A named character vector: the link ID of the outlet of the
#'   network of each reach, named by the link ID of the reach.
#' @noRd
.reach_networks <- function(input, call = rlang::caller_env()) {
  if (!"ds_flowpaths" %in% ihydro_layers(input)$layer_name) {
    cli::cli_abort(
      c(
        "{.arg input} has no flow paths, which say which reaches are in one network.",
        "i" = "Run {.fn trace_flowpaths} (or {.fn process_hydrology}) first."
      ),
      call = call
    )
  }
  # the table has every reach with itself and with each reach downstream of
  # it; the one of them that flows to no other reach is its outlet
  paths <- read_ihydro(input, "ds_flowpaths")
  from <- .link_id_chr(paths$origin_link_id)
  to <- .link_id_chr(paths$destination_link_id)
  outlets <- setdiff(unique(from), from[from != to])
  at_outlet <- to %in% outlets
  stats::setNames(to[at_outlet], from[at_outlet])
}

# ── The pairs of a set of reaches ─────────────────────────────────────────────

#' Distance and shared catchment of every stored pair of a set of reaches
#'
#' @param reaches Link IDs (text), without repeats.
#' @return A data frame with a row for each ordered pair that
#'   [generate_pdist()] stored: `from`, `to`, `distance`, `shared` (the
#'   proportion of catchment shared; 0 for a pair on different branches) and
#'   `connected` (whether one reach is upstream of the other).
#' @noRd
.pairwise_table <- function(input, reaches, call = rlang::caller_env()) {
  tables <- ihydro_layers(input)$layer_name
  missing_tables <- setdiff(c("fcon_pwise_dist", "funcon_pwise_dist"), tables)
  if (length(missing_tables) > 0L) {
    cli::cli_abort(
      c(
        "{.arg input} has no pairwise distances.",
        "i" = "Run {.fn generate_pdist} first, or use {.code measure = \"euclidean\"}."
      ),
      call = call
    )
  }
  con <- DBI::dbConnect(RSQLite::SQLite(), input$outfile, flags = RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  .check_distances_measured(con, reaches, call = call)

  # the IDs go in a temporary table, which is not part of the GeoPackage
  DBI::dbWriteTable(con, "matrix_reaches", data.frame(link_id = reaches), temporary = TRUE)
  among_reaches <- function(table, columns) {
    DBI::dbGetQuery(con, paste0(
      "SELECT p.origin AS origin, p.destination AS destination, ", columns, " ",
      "FROM ", table, " AS p ",
      "JOIN temp.matrix_reaches AS a ON p.origin = a.link_id ",
      "JOIN temp.matrix_reaches AS b ON p.destination = b.link_id ",
      "WHERE p.origin <> p.destination"
    ))
  }
  # flow-connected pairs are stored once, from the upstream reach
  connected <- among_reaches(
    "fcon_pwise_dist",
    "p.directed_path_length AS distance, p.prop_shared_catchment AS shared"
  )
  # pairs on different branches are stored in both orders
  branches <- among_reaches("funcon_pwise_dist", "p.undirected_path_length AS distance")

  up <- .link_id_chr(connected$origin)
  down <- .link_id_chr(connected$destination)
  data.frame(
    from = c(up, down, .link_id_chr(branches$origin)),
    to = c(down, up, .link_id_chr(branches$destination)),
    distance = c(connected$distance, connected$distance, branches$distance),
    shared = c(connected$shared, connected$shared, rep(0, nrow(branches))),
    connected = rep(c(TRUE, FALSE), c(2L * nrow(connected), nrow(branches)))
  )
}

#' Check that distances were computed from a set of reaches
#'
#' [generate_pdist()] computes distances from the reaches with a sampling
#' point only, unless asked for all: say so, instead of returning pairs
#' without a distance.
#'
#' @param con A connection to the GeoPackage.
#' @param reaches Link IDs (text).
#' @noRd
.check_distances_measured <- function(con, reaches, call = rlang::caller_env()) {
  measured <- DBI::dbGetQuery(con, "SELECT DISTINCT origin FROM fcon_pwise_dist")$origin
  not_measured <- setdiff(reaches, .link_id_chr(measured))
  if (length(not_measured) > 0L) {
    cli::cli_abort(
      c(
        "{.arg input} has no distances from {length(not_measured)} of the reaches asked for (e.g. link {.val {utils::head(not_measured, 3)}}).",
        "i" = "{.fn generate_pdist} computed them from the reaches with a sampling point only. Rerun it with {.code pwise_all_links = TRUE}."
      ),
      call = call
    )
  }
  invisible(reaches)
}

#' The dissimilarity of each pair
#'
#' @param pairs Data frame from `.pairwise_table()`.
#' @inheritParams pairwise_matrix
#' @return Numeric vector, one value per pair.
#' @noRd
.pairwise_measure <- function(pairs, measure, range) {
  switch(
    measure,
    stream = pairs$distance,
    flow_connected = ifelse(pairs$connected, pairs$distance, NA_real_),
    shared_catchment = 1 - pairs$shared,
    tail_up = 1 - sqrt(pairs$shared) * exp(-pairs$distance / range)
  )
}

#' A square matrix between reaches, from the values of their pairs
#'
#' @param reaches Link IDs: the rows and columns.
#' @param pairs Data frame with `from`, `to` and `value`.
#' @param fill The value of pairs that are not in `pairs`.
#' @return A matrix with 0 on the diagonal.
#' @noRd
.square_matrix <- function(reaches, pairs, fill) {
  m <- matrix(
    fill,
    nrow = length(reaches),
    ncol = length(reaches),
    dimnames = list(reaches, reaches)
  )
  row <- match(pairs$from, reaches)
  column <- match(pairs$to, reaches)
  among <- !is.na(row) & !is.na(column)
  m[cbind(row[among], column[among])] <- pairs$value[among]
  diag(m) <- 0
  m
}
