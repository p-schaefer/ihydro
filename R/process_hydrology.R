#' Process Hydrology
#'
#' This function processes hydrology data by performing flow direction analysis, generating vectors, and tracing flowpaths. It takes a digital elevation model (DEM) and various parameters to customize the processing steps. The function returns an `ihydro` object containing the processed hydrology data.
#'
#' @inheritParams process_flowdir
#' @inheritParams generate_vectors
#' @inheritParams trace_flowpaths
#' @param stream_keep_connect How to handle gaps that `stream_keep_thresh`
#'   cuts into the stream network (a stretch removed between two kept ones;
#'   see Details in [process_flowdir()]):
#'   - `"reconnect"` (default): keep the trimmed network, and point each link
#'     that ends at a gap to the link its D8 flow path reaches
#'     (`reconnect_gaps = TRUE` in [generate_vectors()]). Catchments are
#'     complete; stream lines, raster-derived attributes (stream orders,
#'     `USChnLn_Fr`, ...) and distances along the network still have the gaps.
#'   - `"fill"`: keep the D8 flow path downstream of every kept stream cell
#'     (`stream_keep_fill = TRUE` in [process_flowdir()]). The network has no
#'     gaps, and all attributes are computed on it, but it gains links that do
#'     not follow `burn_streams`.
#'   - `"none"`: leave them (the behaviour before 0.1.1). A warning reports
#'     links that end at a gap; catchments of the links below a gap miss the
#'     area above it.
#'
#'   Ignored without `stream_keep_thresh`.
#'
#' @return An `ihydro` object.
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
#' # Process Hydrology
#' ihydro_obj <- ihydro::process_hydrology(
#'    dem = ex_dem,
#'    threshold = 1000,
#'    burn_streams = ex_streams,
#'    burn_depth = 5,
#'    burn_slope_dist = 250,
#'    burn_slope_depth = 5,
#'    min_length = 3,
#'    depression_corr = "breach",
#'    points = ex_points,
#'    site_id_col = "site_id",
#'    snap_distance = 150,
#'    break_on_noSnap = FALSE,
#'    pwise_dist = TRUE,
#'    pwise_all_links = TRUE,
#'    output_filename = output_gpkg,
#'    return_products = TRUE,
#'    verbose = TRUE
#' )
#'
#' }
#'

process_hydrology <- function(
  dem,
  output_filename,
  threshold,
  burn_streams = NULL,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  stream_keep_connect = c("reconnect", "fill", "none"),
  min_length = NULL,
  depression_corr = c(NULL, "fill", "breach"),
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
  # ── Validation ──────────────────────────────────────────────────────────
  if (!is.integer(threshold)) {
    if (as.integer(threshold) != threshold) {
      cli::cli_alert_info("{.arg threshold} was converted to an integer.")
    }
    threshold <- as.integer(threshold)
  }
  if (
    !is.null(burn_streams) && (is.null(burn_depth) && is.null(burn_slope_depth))
  ) {
    cli::cli_abort(
      "{.arg burn_depth} and/or {.arg burn_slope_depth} must be provided when {.arg burn_streams} is present"
    )
  }
  if (!is.null(burn_streams)) {
    if (!is.null(burn_depth) && !is.numeric(burn_depth)) {
      cli::cli_abort("{.arg burn_depth} must be numeric.")
    }
    if (!is.null(burn_slope_dist) && !is.numeric(burn_slope_dist)) {
      cli::cli_abort("{.arg burn_slope_dist} must be numeric.")
    }
    if (!is.null(burn_slope_depth) && !is.numeric(burn_slope_depth)) {
      cli::cli_abort("{.arg burn_slope_depth} must be numeric.")
    }
  }

  if (!is.null(min_length) && !is.numeric(min_length)) {
    cli::cli_abort("{.arg min_length} must be numeric.")
  }
  if (!is.logical(return_products)) {
    cli::cli_abort(
      "{.arg return_products} must be {.code TRUE} or {.code FALSE}."
    )
  }
  if (!is.logical(compress)) {
    cli::cli_abort("{.arg compress} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.logical(verbose)) {
    cli::cli_abort("{.arg verbose} must be {.code TRUE} or {.code FALSE}.")
  }
  burn_depth <- as.integer(burn_depth)

  if (!is.logical(pwise_dist)) {
    cli::cli_abort("{.arg pwise_dist} must be {.code TRUE} or {.code FALSE}.")
  }
  pwise_position <- rlang::arg_match(pwise_position)
  if (!is.logical(return_products)) {
    cli::cli_abort(
      "{.arg return_products} must be {.code TRUE} or {.code FALSE}."
    )
  }
  if (!is.logical(compress)) {
    cli::cli_abort("{.arg compress} must be {.code TRUE} or {.code FALSE}.")
  }
  if (!is.logical(break_on_noSnap)) {
    cli::cli_abort(
      "{.arg break_on_noSnap} must be {.code TRUE} or {.code FALSE}."
    )
  }
  if (!is.logical(verbose)) {
    cli::cli_abort("{.arg verbose} must be {.code TRUE} or {.code FALSE}.")
  }

  if (!is.null(points)) {
    points <- sf::st_as_sf(process_input(points))
    validate_site_id_col(site_id_col)
    if (!site_id_col %in% names(points)) {
      cli::cli_abort("{.arg site_id_col} must be a column in {.arg points}.")
    }
  }

  temp_dir <- .ensure_temp_dir(temp_dir)
  # returned products can still reference files in temp_dir
  on.exit(if (!isTRUE(return_products)) .cleanup_temp_dir(temp_dir), add = TRUE)
  output_filename <- normalizePath(output_filename, mustWork = FALSE)
  if (!grepl("\\.gpkg$", output_filename)) {
    cli::cli_abort("{.arg output_filename} must end in {.val .gpkg}.")
  }
  extra_attr <- match.arg(extra_attr, several.ok = TRUE)
  stream_keep_connect <- match.arg(stream_keep_connect)

  # ── Pipeline ────────────────────────────────────────────────────────────
  if (verbose) {
    cli::cli_alert_info("Processing flow direction")
  }
  hydro_out <- process_flowdir(
    dem = dem,
    threshold = threshold,
    burn_streams = burn_streams,
    burn_depth = burn_depth,
    burn_slope_dist = burn_slope_dist,
    burn_slope_depth = burn_slope_depth,
    stream_keep_thresh = stream_keep_thresh,
    chunk_size = chunk_size,
    stream_keep_burnbuff = stream_keep_burnbuff,
    stream_keep_dembuff = stream_keep_dembuff,
    stream_keep_fill = stream_keep_connect == "fill",
    min_length = min_length,
    depression_corr = depression_corr,
    return_products = return_products,
    output_filename = output_filename,
    temp_dir = temp_dir,
    compress = compress,
    verbose = verbose
  )

  if (verbose) {
    cli::cli_alert_info("Generating vectors")
  }
  hydro_out <- generate_vectors(
    input = hydro_out,
    extra_attr = extra_attr,
    points = points,
    site_id_col = site_id_col,
    snap_distance = snap_distance,
    break_on_noSnap = break_on_noSnap,
    reconnect_gaps = stream_keep_connect == "reconnect",
    return_products = return_products,
    temp_dir = temp_dir,
    compress = compress,
    verbose = verbose
  )

  if (verbose) {
    cli::cli_alert_info("Tracing flowpaths")
  }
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
