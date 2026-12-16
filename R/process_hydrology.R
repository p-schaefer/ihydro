#' Build a stream network from a DEM in one call
#'
#' Runs the hydrology workflow: [process_flowdir()] (flow direction, flow
#' accumulation and streams), [generate_vectors()] (stream lines, links,
#' sampling points and subbasins) and [trace_flowpaths()] (upstream and
#' downstream flow paths, and optionally pairwise in-stream distances). All
#' results are written to one GeoPackage.
#'
#' @details
#' The arguments are those of the three functions; their help pages describe
#' each step and the layers it writes.
#'
#' With `stream_heads`, the streams are the D8 flow paths from given stream
#' heads (`"burn_streams"`: the upstream ends of the mapped streams) down to
#' the edge of the DEM, and `threshold` is not needed. Where such a flow path
#' is away from every mapped stream, it is a *virtual* stream; see
#' [process_flowdir()] and [generate_vectors()].
#'
#' With `stream_keep_thresh`, the streams extracted with `threshold` are
#' trimmed to those that follow `burn_streams`. Flow direction, flow
#' accumulation and catchments remain those of the DEM. Where a stretch is
#' trimmed away below a kept stream, the D8 flow path across it is kept as a
#' virtual stream, so the network stays connected; see
#' `vignette("stream-keep")`.
#'
#' @inheritParams process_flowdir
#' @inheritParams generate_vectors
#' @inheritParams trace_flowpaths
#' @param return_products Logical. If `TRUE`, the products of the three steps
#'   are also returned in the result (see `return_products` of each). Default
#'   `FALSE`.
#'
#' @return An `ihydro` object: a list whose element `outfile` is the path of
#'   the GeoPackage. The GeoPackage holds the layers and tables written by
#'   [process_flowdir()], [generate_vectors()] and [trace_flowpaths()].
#'
#' @seealso `vignette("ihydro")` for the whole workflow, and
#'   `vignette("hydrology")` for its steps. [summary()][summary.ihydro] and
#'   [plot()][plot.ihydro] for a first look at the result. [get_catchment()],
#'   [process_loi()] and [fasttrib_points()] for what comes next.
#'
#' @examples
#' \dontrun{
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250,
#'   break_on_noSnap = FALSE,
#'   pwise_dist = TRUE
#' )
#'
#' # The layers of the GeoPackage, the size of the network, and a map of it
#' hydro
#' summary(hydro)
#' plot(hydro)
#'
#' ihydro_layers(hydro)
#' }
#'
#' @export
process_hydrology <- function(
  dem,
  output_filename,
  threshold = NULL,
  burn_streams = NULL,
  burn_method = NULL,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  burn_slope_shape = 2,
  stream_heads = NULL,
  virtual_dist = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  min_length = NULL,
  depression_corr = c("fill", "breach", "breach_least_cost", "none"),
  breach_dist = NULL,
  extra_attr = c(
    "link_slope",
    "cont_slope",
    "USChnLn_To",
    "Elevation",
    "StOrd_Hack",
    "StOrd_Str",
    "StOrd_Hort",
    "StOrd_Shr"
  ),
  points = NULL,
  snap_distance = NULL,
  break_on_noSnap = TRUE,
  site_id_col = NULL,
  pwise_dist = FALSE,
  pwise_all_links = FALSE,
  pwise_position = c("site_outlet", "midpoint", "outlet"),
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
) {
  # ── Check every step's arguments before the first step starts ──────────
  # (process_flowdir(), the first step, checks the trimming arguments)
  threshold <- .check_flowdir_args(
    threshold = threshold,
    burn_streams = burn_streams,
    burn_method = burn_method,
    burn_depth = burn_depth,
    burn_slope_dist = burn_slope_dist,
    burn_slope_depth = burn_slope_depth,
    burn_slope_shape = burn_slope_shape,
    stream_heads = stream_heads,
    virtual_dist = virtual_dist,
    min_length = min_length,
    breach_dist = breach_dist
  )
  .check_flag(return_products)
  .check_flag(compress)
  .check_flag(verbose)
  .check_flag(pwise_dist)
  pwise_position <- rlang::arg_match(pwise_position)
  .check_flag(break_on_noSnap)

  if (!is.null(points)) {
    points <- sf::st_as_sf(.process_input(points))
    .check_site_id_col(site_id_col)
    if (!site_id_col %in% names(points)) {
      cli::cli_abort("{.arg site_id_col} must be a column in {.arg points}.")
    }
  }

  temp_dir <- .ensure_temp_dir(temp_dir)
  # returned products can still reference files in temp_dir
  on.exit(if (!isTRUE(return_products)) .cleanup_temp_dir(temp_dir), add = TRUE)
  output_filename <- normalizePath(output_filename, mustWork = FALSE)
  .check_gpkg_path(output_filename)
  extra_attr <- .match_extra_attr(extra_attr)
  depression_corr <- .match_depression_corr(
    depression_corr,
    burned = !is.null(burn_streams) &&
      .match_burn_method(burn_method, burn_depth, burn_slope_dist, burn_slope_depth) %in% c("carve", "slope")
  )

  # ── Pipeline ────────────────────────────────────────────────────────────
  .say(verbose, "Processing flow direction")
  hydro_out <- process_flowdir(
    dem = dem,
    threshold = threshold,
    burn_streams = burn_streams,
    burn_method = burn_method,
    burn_depth = burn_depth,
    burn_slope_dist = burn_slope_dist,
    burn_slope_depth = burn_slope_depth,
    burn_slope_shape = burn_slope_shape,
    stream_heads = stream_heads,
    virtual_dist = virtual_dist,
    stream_keep_thresh = stream_keep_thresh,
    chunk_size = chunk_size,
    stream_keep_burnbuff = stream_keep_burnbuff,
    stream_keep_dembuff = stream_keep_dembuff,
    min_length = min_length,
    depression_corr = depression_corr,
    breach_dist = breach_dist,
    return_products = return_products,
    output_filename = output_filename,
    temp_dir = temp_dir,
    compress = compress,
    verbose = verbose
  )

  .say(verbose, "Generating vectors")
  hydro_out <- generate_vectors(
    input = hydro_out,
    extra_attr = extra_attr,
    points = points,
    site_id_col = site_id_col,
    snap_distance = snap_distance,
    break_on_noSnap = break_on_noSnap,
    return_products = return_products,
    temp_dir = temp_dir,
    compress = compress,
    verbose = verbose
  )

  .say(verbose, "Tracing flowpaths")
  hydro_out <- trace_flowpaths(
    input = hydro_out,
    return_products = return_products,
    temp_dir = temp_dir,
    pwise_dist = pwise_dist,
    pwise_all_links = pwise_all_links,
    pwise_position = pwise_position,
    verbose = verbose
  )

  hydro_out
}
