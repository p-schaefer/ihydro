#' Generate pairwise distances
#'
#' Computes flow-connected and flow-unconnected pairwise in-stream distances
#' between stream links, including proportion of shared catchment area.
#'
#' @details
#' This function computes pairwise distances between stream links based on the
#' flow paths traced by [trace_flowpaths()]. It generates two tables in the
#' GeoPackage database: `fcon_pwise_dist` for flow-connected pairs of links,
#' and `funcon_pwise_dist` for flow-unconnected pairs.
#'
#' Distances are point-to-point in-stream lengths (in the units of
#' `link_lngth`). Each link is represented by one point, chosen with
#' `position`:
#' - `"site_outlet"` (default): links that end at a sampling point are
#'   measured from their outlet, all other links from their midpoint.
#'   [generate_vectors()] splits the stream at each sampling point and gives
#'   the link above it a decimal `link_id` (e.g. `10.1`), so links with a
#'   decimal `link_id` are measured from the sampling point itself, and
#'   distances between sampling points are exact (as in SSN models). Without
#'   sampling points this is the same as `"midpoint"`.
#' - `"midpoint"`: every link is measured from half way along it. Two links
#'   that meet at one confluence are then a positive distance apart.
#' - `"outlet"`: every link is measured from its outlet (pour point).
#' - Flow-connected pairs (`fcon_pwise_dist`; the origin is upstream of, or
#'   the same link as, the destination): `directed_path_length` is the
#'   in-stream length from the origin's point down to the destination's
#'   point, and `undirected_path_length` is the same value. A link with itself
#'   has distance 0. `prop_shared_catchment` is the origin's catchment area as
#'   a proportion of the destination's (`prop_shared_logcatchment` the same
#'   for log-areas).
#' - Flow-unconnected pairs (`funcon_pwise_dist`; links on different branches
#'   that share a downstream link): `undirected_path_length` is `a + b`, where
#'   `a` and `b` are the in-stream lengths from each link's point down to the
#'   confluence where the two branches meet. The link below that confluence,
#'   and everything further downstream, are not part of the distance.
#'   `directed_path_length`, `prop_shared_catchment` and
#'   `prop_shared_logcatchment` are 0.
#'
#' For example, with `position = "midpoint"`, a link A that flows directly
#' into a link J is `len(A)/2 + len(J)/2` from it; two links A and B that meet
#' at one confluence are `len(A)/2 + len(B)/2` apart; and with A flowing
#' through X to a confluence with B, A and B are `len(A)/2 + len(X) +
#' len(B)/2` apart. With `position = "outlet"` these are `len(J)`, 0 and
#' `len(X)`. With `position = "site_outlet"`, the half-lengths of sampled
#' links are left out: if A and B are sampled and X is not, A and B are
#' `len(X)` apart, and A is `len(J)/2` from an unsampled J.
#'
#' Distances are rounded to 6 decimal places. The function is designed to be
#' efficient and can handle large networks, but the runtime may increase with
#' the size and complexity of the stream network. It is recommended to run
#' this function on a machine with sufficient resources and to use the
#' `verbose` option to monitor progress.
#'
#' @param input An `ihydro` object from [trace_flowpaths()].
#' @param pwise_all_links Logical. Calculate all flow un-connected pairwise distances?
#' @param verbose Logical.
#' @param return_products Logical. If `TRUE`, the `funcon_pwise_dist` and
#'   `fcon_pwise_dist` tables are also returned (as tibbles) in the result,
#'   in addition to being written to the GeoPackage.
#' @param position Where on each link the distances are measured from:
#'   `"site_outlet"` (default) for the outlet of links with a sampling point
#'   and the midpoint of all others, `"midpoint"` for half way along every
#'   link, or `"outlet"` for the downstream end (pour point) of every link.
#'   See Details.
#'
#' @return The input `ihydro` object with distance tables added.
#' The contained tables in the output GeoPackage are:
#' - `funcon_pwise_dist`: Pairwise flow-unconnected distances between links.
#' - `fcon_pwise_dist`: Pairwise flow-connected distances between links.
#' The function returns an `ihydro` object containing references to the flowpath tables, which can be accessed using [read_ihydro()] or listed with [ihydro_layers()].
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Example usage
#' tdir <- tempdir()
#'
#' ex_dem <- ex_data("elev_ned_30m.tif")
#' ex_streams <- ex_data("streams.shp")
#' ex_points <- ex_data("sites_nc.shp")
#' output_gpkg <- file.path(tdir, "output.gpkg")
#'
#' ihydro_obj <- ihydro::process_flowdir(
#'    dem = ex_dem,
#'    threshold = 1000,
#'    burn_streams = ex_streams,
#'    burn_depth = 5,
#'    burn_slope_dist = 250,
#'    burn_slope_depth = 5,
#'    min_length = 3,
#'    depression_corr = "breach",
#'    output_filename = output_gpkg,
#'    return_products = TRUE,
#'    verbose = TRUE
#' )
#'
#' ihydro::generate_vectors(
#'    input = ihydro_obj,
#'    points = ex_points,
#'    site_id_col = "site_id",
#'    snap_distance = 150,
#'    break_on_noSnap = FALSE,
#'    return_products = TRUE,
#'    verbose = TRUE
#' )
#'
#' ihydro::trace_flowpaths(
#'   input = ihydro_obj,
#'   pwise_dist = TRUE,
#'   pwise_all_links = FALSE,
#'   return_products = TRUE,
#'   verbose = TRUE
#' )
#'
#' ihydro::generate_pdist(
#'   input = ihydro_obj,
#'   pwise_all_links = TRUE,
#'   return_products = TRUE,
#'   verbose = TRUE
#' )
#'
#' ihydro::ihydro_layers(ihydro_obj, n = Inf)
#'
#' pwise_dist <- dplyr::bind_rows(
#'   ihydro::read_ihydro(hydro_out,"fcon_pwise_dist") |>
#'     dplyr::mutate(dist_type = "Flow Connected"),
#'   ihydro::read_ihydro(hydro_out,"funcon_pwise_dist") |>
#'     dplyr::mutate(dist_type = "Flow Unconnected")
#' )
#'
#' lines_out <- ihydro::read_ihydro(hydro_out,"stream_lines") |>
#'   dplyr::mutate(link_id = as.character(link_id)) |>
#'   dplyr::left_join(
#'     pwise_dist |>
#'       dplyr::filter(dist_type == "Flow Connected") |>
#'       dplyr::filter(origin == "200"),
#'     by = c("link_id" = "destination")
#' )
#'
#' mapview::mapview(lines_out, zcol = "directed_path_length", layer.name = "Flow-connected distance to link 200")
#'
#' }
#'

generate_pdist <- function(
  input,
  verbose = FALSE,
  return_products = FALSE,
  pwise_all_links = FALSE,
  position = c("site_outlet", "midpoint", "outlet")
) {
  .check_ihydro(input)
  position <- rlang::arg_match(position)

  if (!is.logical(verbose)) {
    cli::cli_abort("{.arg verbose} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.logical(pwise_all_links)) {
    cli::cli_abort(
      "{.arg pwise_all_links} must be {.code TRUE} or {.code FALSE}."
    )
  }

  if (pwise_all_links) {
    cli::cli_alert_info(
      "pwise_all_links = TRUE can be very slow for large datasets."
    )
  }

  db_fp <- input$outfile

  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)

  site_id_col <- .read_site_id_col(db_fp)
  if (pwise_all_links) {
    site_id_col <- "link_id"
  }

  attr <- dplyr::tbl(con, "stream_links_attr")
  ds <- dplyr::tbl(con, "ds_flowpaths") |>
    dplyr::distinct(origin_link_id, destination_link_id)

  # Links whose distances are needed as origins
  origins <- attr |>
    dplyr::filter(!is.na(dbplyr::sql(site_id_col))) |>
    dplyr::select(origin_link_id = link_id)

  # Downstream paths from those origins (each origin pairs with itself too)
  ds_origins <- ds |>
    dplyr::inner_join(origins, by = "origin_link_id")

  # ── Position of each link's point along its flow path ───────────────────
  # `dist_below`: in-stream length from the link's outlet to the network
  # outlet (the links strictly downstream of it). It is taken from
  # `ds_flowpaths`, the same paths that define which pairs are flow-connected.
  # `point_dist`: distance of the link's point (see `position`) to the
  # network outlet. `top_dist`: distance of the link's upstream end (the
  # confluence above it) to the network outlet.
  needed <- ds_origins |>
    dplyr::distinct(link_id = destination_link_id)

  below <- ds |>
    dplyr::filter(origin_link_id != destination_link_id) |>
    dplyr::semi_join(needed, by = c("origin_link_id" = "link_id")) |>
    dplyr::inner_join(
      attr |> dplyr::select(link_id, link_lngth),
      by = c("destination_link_id" = "link_id")
    ) |>
    dplyr::group_by(link_id = origin_link_id) |>
    dplyr::summarize(dist_below = sum(link_lngth, na.rm = TRUE)) |>
    dplyr::ungroup()

  # Where the point sits, as a fraction of the link length above its outlet.
  # generate_vectors() splits the stream at each sampling point and gives the
  # link above it a decimal link_id (e.g. 10.1), so the outlet of a link with a
  # decimal id is a sampling point. Stream links have integer ids.
  point_frac <- switch(
    position,
    midpoint = 0.5,
    outlet = 0,
    site_outlet = dbplyr::sql(
      "(CASE WHEN CAST(link_id AS REAL) = CAST(CAST(link_id AS REAL) AS INTEGER) THEN 0.5 ELSE 0 END)"
    )
  )

  link_pos <- attr |>
    dplyr::semi_join(needed, by = "link_id") |>
    dplyr::left_join(below, by = "link_id") |>
    dplyr::mutate(
      dist_below = dplyr::coalesce(dist_below, 0),
      point_dist = dist_below + link_lngth * !!point_frac,
      top_dist = dist_below + link_lngth
    ) |>
    dplyr::select(link_id, point_dist, top_dist) |>
    dplyr::compute(temporary = TRUE, indexes = list("link_id"))

  # ── Flow-connected distances ────────────────────────────────────────────
  DBI::dbExecute(con, "DROP TABLE IF EXISTS fcon_pwise_dist")

  if (verbose) {
    cli::cli_alert_info("Calculating flow-connected distances")
  }

  # Pre-compute catchment areas per pour point
  us_catchment <- dplyr::tbl(con, "us_flowpaths") |>
    dplyr::left_join(
      attr |>
        dplyr::select(link_id, sbbsn_area),
      by = c("origin_link_id" = "link_id")
    ) |>
    dplyr::group_by(pour_point_id) |>
    dplyr::summarize(catchment_area = sum(sbbsn_area, na.rm = TRUE)) |>
    dplyr::ungroup()

  # Distances are differences of positions, rounded to remove floating point
  # noise from the summation (so a link with itself, or two links meeting at
  # one confluence with `position = "outlet"`, give exactly 0).
  ds_origins |>
    dplyr::rename(
      origin = origin_link_id,
      destination = destination_link_id
    ) |>
    dplyr::left_join(
      link_pos |> dplyr::select(origin = link_id, origin_point = point_dist),
      by = "origin"
    ) |>
    dplyr::left_join(
      link_pos |>
        dplyr::select(destination = link_id, destination_point = point_dist),
      by = "destination"
    ) |>
    dplyr::mutate(
      directed_path_length = round(origin_point - destination_point, 6)
    ) |>
    dplyr::select(origin, destination, directed_path_length) |>
    dplyr::left_join(
      us_catchment |>
        dplyr::rename(
          origin = pour_point_id,
          origin_catchment = catchment_area
        ),
      by = "origin"
    ) |>
    dplyr::left_join(
      us_catchment |>
        dplyr::rename(
          destination = pour_point_id,
          destination_catchment = catchment_area
        ),
      by = "destination"
    ) |>
    # Every row here is flow-connected, so the shared catchment is the
    # origin's catchment as a proportion of the destination's (1 for a link
    # with itself). It does not depend on the path length.
    dplyr::mutate(
      prop_shared_catchment = as.numeric(origin_catchment) /
        as.numeric(destination_catchment),
      prop_shared_logcatchment = log(as.numeric(origin_catchment)) /
        log(as.numeric(destination_catchment)),
      undirected_path_length = directed_path_length
    ) |>
    dplyr::select(-origin_catchment, -destination_catchment) |>
    dplyr::compute(
      name = "fcon_pwise_dist",
      temporary = FALSE,
      overwrite = TRUE,
      indexes = c("origin", "destination")
    )

  # ── Flow-unconnected distances ──────────────────────────────────────────
  DBI::dbExecute(con, "DROP TABLE IF EXISTS funcon_pwise_dist")

  if (verbose) {
    cli::cli_alert_info("Calculating flow-unconnected distances")
  }

  # For each origin and each link m downstream of it (m included), the
  # in-stream length from the origin's point down to the top of m. For two
  # flow-unconnected origins, the common downstream link with the shortest
  # combined length is the junction link (the first one below the confluence
  # where they meet), so the minimum over m is the length from each point down
  # to that confluence: the junction link and everything below it are excluded.
  legs <- ds_origins |>
    dplyr::left_join(
      link_pos |> dplyr::select(origin_link_id = link_id, point_dist),
      by = "origin_link_id"
    ) |>
    dplyr::left_join(
      link_pos |> dplyr::select(destination_link_id = link_id, top_dist),
      by = "destination_link_id"
    ) |>
    dplyr::transmute(
      midpoint = destination_link_id,
      origin = origin_link_id,
      leg_length = point_dist - top_dist
    ) |>
    dplyr::compute(temporary = TRUE, indexes = list("midpoint", "origin"))

  dplyr::full_join(
    legs |>
      dplyr::select(
        midpoint,
        origin_p1 = origin,
        leg_length_p1 = leg_length
      ),
    legs |>
      dplyr::select(
        midpoint,
        origin_p2 = origin,
        leg_length_p2 = leg_length
      ),
    by = "midpoint"
  ) |>
    dplyr::filter(origin_p1 != origin_p2) |>
    dplyr::anti_join(
      ds |>
        dplyr::select(
          origin_p2 = destination_link_id,
          origin_p1 = origin_link_id
        ),
      by = c("origin_p1", "origin_p2")
    ) |>
    dplyr::anti_join(
      ds |>
        dplyr::select(
          origin_p1 = destination_link_id,
          origin_p2 = origin_link_id
        ),
      by = c("origin_p1", "origin_p2")
    ) |>
    dplyr::group_by(origin = origin_p1, destination = origin_p2) |>
    dplyr::summarise(
      undirected_path_length = round(
        min(leg_length_p1 + leg_length_p2, na.rm = TRUE),
        6
      ),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      directed_path_length = 0,
      prop_shared_catchment = 0,
      prop_shared_logcatchment = 0
    ) |>
    dplyr::compute(
      name = "funcon_pwise_dist",
      temporary = FALSE,
      overwrite = TRUE,
      indexes = c("origin", "destination")
    )

  if (return_products) {
    input$funcon_pwise_dist <- read_ihydro(input, "funcon_pwise_dist")
    input$fcon_pwise_dist <- read_ihydro(input, "fcon_pwise_dist")
  }

  structure(input, class = "ihydro")
}
