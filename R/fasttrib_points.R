#' Fast attribution of sampling points with distance-weighted landscape summaries
#'
#' Extracts weighted summaries of layers of interest (LOI) from upstream
#' catchments and returns a table of attributes per sampling point.
#' Supports numeric and categorical rasters, multiple inverse-distance
#' weighting schemes.
#'
#' @details
#' The function performs the following steps:
#' 1. Normalizes all file inputs to `ihydro` objects for consistent handling.
#' 2. Validates the presence of LOI data and resolves target sampling points or link IDs.
#' 3. Validates the presence of or prepares inverse distance weights if specified in the weighting scheme.
#' 4. Sums cell values (and weighted values) per subbasin, and adds them up
#'    over each target's upstream subbasins. Outlet-targeted weights (iFLO,
#'    HAiFLO) are processed one unnested group at a time, on the group's extent.
#' 5. Only for lumped medians/quantiles: retrieves the upstream catchment
#'    polygons and summarises them with [exactextractr::exact_extract()].
#' 6. Joins the attributes with the target IDs and writes the final output to a CSV file.
#'
#' **Statistics.** Only cells where both the layer and the weight are present
#' are used.
#' - Lumped mean, min, max and sum are over the catchment's cells; lumped
#'   SD and variance are sample statistics (denominator `n - 1`).
#' - Distance-weighted means are `sum(w x) / sum(w)`. Distance-weighted SDs
#'   follow `distwtd_sd` of `hydroweight::hydroweight_attributes()`:
#'   `sqrt(sum(w (x - mu)^2) / (sum(w) (M - 1) / M))`, with `M` the number of
#'   cells with a non-zero weight. With equal weights this is the sample SD.
#'   SDs are `NA` with fewer than two such cells, and 0 for a constant layer.
#' - Categorical proportions are the share of the catchment's cells in each
#'   class (lumped), or `sum(w x) / sum(w)` over the cells with a weight.
#'
#' The weighting layers are defined in [prep_weights()].
#'
#' @param input An `ihydro` object (from [process_hydrology()]).
#' @param out_filename Character. CSV output path.
#' @param loi_file Optional `ihydro` object or `.gpkg` path with LOI layers.
#'   Defaults to the layers inside `input`.
#' @param loi_cols Character vector of LOI column names, or `NULL` for all.
#' @param iDW_file Optional `ihydro` object or `.gpkg` path for pre-computed
#'   inverse-distance weights (from [prep_weights()]). If `NULL`, the weights
#'   needed for the targets are computed in a temporary file.
#' @param sample_points Character vector of site IDs, or `NULL` for all.
#' @param link_id Character vector of link IDs, or `NULL`.
#' @param weighting_scheme Character vector. Any of `"lumped"`, `"iFLS"`,
#'   `"HAiFLS"`, `"iFLO"`, `"HAiFLO"`.
#' @param loi_numeric_stats Character vector of statistics for numeric LOI
#'   layers. Any of `"mean"`, `"sd"`, `"variance"`, `"median"`, `"min"`,
#'   `"max"`, `"sum"`. Categorical LOI layers are always summarised as the
#'   proportion of each class (`<class>_<scheme>_prop`) and are not affected by
#'   this argument. `"median"`, `"min"`, `"max"` (and `quantiles`) are only
#'   returned for the `"lumped"` scheme.
#'
#'   Lumped medians and quantiles are computed with the coverage-weighted
#'   quantile of [exactextractr::exact_extract()], which interpolates between
#'   the distinct values found in a catchment. They are exact for continuous
#'   layers without repeated values; otherwise they are accurate to within
#'   about one step between adjacent distinct values (roughly 1/k of the
#'   layer's range for a layer with k evenly spaced values). For layers with
#'   few distinct values (as a rough guide, fewer than about 10) the result
#'   barely reflects how much of the catchment each value covers. Such layers
#'   are better supplied to [process_loi()] as `cat_inputs`, which gives the
#'   area proportion of each value.
#' @param mem_fraction Numeric. Value between 0.1 and 0.9 (inclusive); other
#'   values give an error. The fraction of RAM that may be used by the program.
#'   When several runs share a machine, give each a small share (e.g. 0.15).
#' @param quantiles Numeric vector of probabilities in \[0, 1\] for lumped
#'   quantiles of numeric LOI layers (`NULL` to skip). Returned as columns
#'   named `<var>_lumped_q<100 * p>`, e.g. `slope_lumped_q25`,
#'   `slope_lumped_q2.5`. Computed the same way as `*_lumped_median` (see
#'   `loi_numeric_stats`).
#' @param n_batches Number of tasks the lumped medians/quantiles are split
#'   into (`NULL`: the number of target links divided by the number of
#'   workers).
#' @param temp_dir Temporary directory for intermediate files. Removed at the
#'   end only if this call created it.
#' @param verbose Logical.
#' @param ... `inv_function`: the inverse-distance function used when
#'   `iDW_file` is `NULL` (default `function(x) (x * 0.001 + 1)^-1`).
#'
#' @return A data.frame of weighted attributes, also written to `out_filename`.
#' @export
#'
#' @seealso [process_hydrology()], [process_loi()], [prep_weights()],
#'
#' @rdname fasttrib_points
#'
#' @examples
#' \dontrun{
#' # Example usage
#' library(ihydro)
#'
#' future::plan(future::multisession(workers = 3))
#'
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
#' # Process LOI
#' ex_loc <- tempdir()
#'
#' ex_dem <- ex_data("elev_ned_30m.tif")
#' toy_dem <- terra::writeRaster(ex_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)
#' ex_data("landuse_r.tif") %>%
#'  setNames("LC") %>%
#'  terra::writeRaster(file.path(ex_loc, "LC.tif"), overwrite = TRUE)
#'
#' terra::writeVector(
#'  ex_data("geology.shp"),
#'  file.path(ex_loc, "geology.shp"),
#'  overwrite = T
#' )
#' terra::writeVector(
#'  ex_data("pointsources.shp"),
#'  file.path(ex_loc, "pointsources.shp"),
#'  overwrite = T
#' )
#'
#' landuse_r_path <- file.path(ex_loc, "LC.tif")
#' geology_path <- file.path(ex_loc, "geology.shp")
#' pointsources_path <- file.path(ex_loc, "pointsources.shp")
#'
#' sf::read_sf(pointsources_path) %>%
#'  dplyr::mutate(pointsource = "pontsrc") %>%
#'  sf::st_buffer(60) %>%
#'  sf::write_sf(file.path(ex_loc, "pointsources.shp"), overwrite = T)
#'
#' pointsources_path <- file.path(ex_loc, "pointsources.shp")
#'
#' whitebox::wbt_slope(
#'  dem = file.path(ex_loc, "toy_dem.tif"),
#'  output = file.path(ex_loc, "slope.tif")
#' )
#'
#' output_filename_loi <- file.path(ex_loc, "Processed_loi.gpkg")
#'
#' loi_combined <- ihydro::process_loi(
#'  dem = toy_dem,
#'  num_inputs = list(
#'    # Can be given as a mixture of input types (file paths, or any sf or terra format)
#'    slope = file.path(ex_loc, "slope.tif")
#'  ),
#'  cat_inputs = list(
#'    # Can be given as a mixture of input types (file paths, or any sf or terra format)
#'    landcover = landuse_r_path,
#'    geology = geology_path,
#'    pointsources = pointsources_path
#'  ),
#'  variable_names = list(
#'    # any unlisted inputs will be used in their entirety
#'    geology = "GEO_NAME", # names listed here will subset those attributes or layers from the inputs
#'    pointsources = "pontsrc"
#'  ),
#'  output_filename = output_filename_loi,
#'  return_products = T,
#'  temp_dir = NULL,
#'  verbose = T
#' )
#'
#' # Attribute sample points
#' output_csv <- file.path(ex_loc, "sample_points_attributes.csv")
#' ihydro::fasttrib_points(
#'  input = ihydro::as_ihydro(output_gpkg),
#'  out_filename = output_csv,
#'  loi_file = ihydro::as_ihydro(output_filename_loi),
#'  loi_cols = NULL,
#'  iDW_file = NULL,
#'  sample_points = c("1", "25", "80"),
#'  link_id = c("100", "200", "800"),
#'  weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
#'  loi_numeric_stats = c("mean", "sd", "median", "min", "max", "sum"),
#'  inv_function = function(x) (x * 0.001 + 1)^-1,
#'  temp_dir = NULL,
#'  verbose = TRUE
#' )
#'
#'
#' }
#'

fasttrib_points <- function(
    input,
    out_filename = NULL,
    loi_file = NULL,
    loi_cols = NULL,
    iDW_file = NULL,
    sample_points = NULL,
    link_id = NULL,
    weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
    loi_numeric_stats = c(
      "mean",
      "sd",
      "variance",
      "median",
      "min",
      "max",
      "sum"
    ),
    quantiles = NULL,
    mem_fraction = 0.5,
    n_batches = NULL,
    temp_dir = NULL,
    verbose = FALSE,
    ...
) {
  # ─ Validate inputs ───────────────────────────
  .check_ihydro(input)

  if (!is.logical(verbose)) {
    cli::cli_abort("{.arg verbose} must be {.code TRUE} or {.code FALSE}.")
  }
  if (
    !is.numeric(mem_fraction) ||
      length(mem_fraction) != 1L ||
      is.na(mem_fraction) ||
      mem_fraction < 0.1 ||
      mem_fraction > 0.9
  ) {
    cli::cli_abort(
      "{.arg mem_fraction} must be a single number between 0.1 and 0.9 (inclusive), not {.val {mem_fraction}}."
    )
  }
  if (!all(quantiles >= 0 & quantiles <= 1)) {
    cli::cli_abort("All values in {.arg quantiles} must be between 0 and 1.")
  }
  if (!is.null(quantiles)) {
    quantiles <- sort(unique(as.numeric(quantiles)))
  }

  loi_numeric_stats <- match.arg(
    loi_numeric_stats,
    several.ok = TRUE,
    choices = c("mean", "sd", "variance", "median", "min", "max", "sum")
  )
  loi_numeric_stats <- stats::setNames(loi_numeric_stats, loi_numeric_stats)

  input_path <- input$outfile
  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)
  n_cores <- .n_workers()

  # ─ Resolve LOI file ──────────────────────────
  loi_file <- .resolve_loi(input, loi_file)
  loi_path <- loi_file$outfile

  loi_meta <- sf::read_sf(loi_path, "loi_meta")
  if (is.null(loi_cols)) {
    loi_cols <- loi_meta$loi_var_nms
  }
  bad_cols <- loi_cols[!loi_cols %in% loi_meta$loi_var_nms]
  if (length(bad_cols) > 0L) {
    cli::cli_abort("LOI columns not found: {.val {bad_cols}}")
  }
  loi_meta <- dplyr::filter(loi_meta, loi_var_nms %in% loi_cols)

  # Check the LOI grid against the DEM before the (slow) weight preparation,
  # so a mismatch fails in seconds rather than after building iDW layers.
  loi_rast_src <- .align_loi_to_dem(
    loi_path = loi_path,
    dem = read_ihydro(input, "dem_final"),
    temp_dir = temp_dir
  )

  # ─ Process iDW ───────────────────────

  if (any(weighting_scheme != "lumped")) {
    if (is.null(iDW_file)) {
      temp_dir_sub <- file.path(temp_dir, basename(tempfile()))
      dir.create(temp_dir_sub, showWarnings = F, recursive = T)
      on.exit(unlink(temp_dir_sub, recursive = T, force = T), add = TRUE)
      args <- list(...)
      inv_function <- args$inv_function
      if (is.null(inv_function)) {
        inv_function <- function(x) (x * 0.001 + 1)^-1
      } else {
        inv_function <- eval(parse(
          text = paste0(deparse(inv_function), collapse = "")
        ))
      }

      fun_dep <- paste0(deparse(inv_function), collapse = "")

      if (verbose) {
        cli::cli_alert_info(c(
          "{.arg iDW_file} is Null. Calculating temporary iDW layers using: {.var {fun_dep}}.\n",
          "To use a different inverse distance function specify {.arg inv_function} in {.fun fasttrib_points}\n",
          "or generate a permanent iDW file with {.fun prep_weights}"
        ))
      }

      iDW_file <- file.path(temp_dir, "temp_idw.gpkg")
      iDW_file <- prep_weights(
        input = input,
        output_filename = iDW_file,
        weighting_scheme = weighting_scheme[weighting_scheme != "lumped"],
        sample_points = sample_points,
        link_id = link_id,
        temp_dir = temp_dir_sub,
        verbose = verbose,
        inv_function = inv_function
      )
    }

    .check_ihydro(iDW_file)
  }

  # ─ Configure external tools ───────────────────────
  old_tool_opts <- .snapshot_tool_options()
  on.exit(.restore_tool_options(old_tool_opts), add = TRUE)

  whitebox::wbt_options(
    exe_path = whitebox::wbt_exe_path(),
    verbose = verbose > 2,
    wd = temp_dir
  )

  .set_terra_options(
    n_cores = 1L,
    temp_dir = temp_dir,
    verbose = verbose > 3
  )

  # ─ Resolve target IDs ─────────────────────────
  target_ids <- .target_id_fun(
    db_fp = input_path,
    sample_points = sample_points,
    link_id = link_id
  )

  # ─ Build subbasin lookup ────────────────────────

  unnest_catchment <- read_ihydro(input, "unnest_catchment")
  site_id_col <- read_ihydro(input, "site_id_col")[[1]]

  subb_ids <- read_ihydro(input, "stream_links_attr") |>
    dplyr::filter(link_lngth > 0) |> # small catchments without streams
    dplyr::filter(link_id %in% target_ids$link_id) |> # small catchments without streams
    dplyr::select(link_id, tidyselect::any_of(site_id_col), USChnLn_To) |>
    dplyr::left_join(
      dplyr::mutate(unnest_catchment, link_id = as.character(link_id)),
      by = c("link_id")
    )

  subb_ids <- subb_ids[!is.na(subb_ids$unn_group), ]

  subb_lookup <- ihydro::read_ihydro(
    input,
    "us_flowpaths"
  ) |>
    dplyr::select(
      final_link_id = pour_point_id,
      link_id = origin_link_id #subbasin ID
    ) |>
    dplyr::filter(
      final_link_id %in% subb_ids$link_id
    )

  # ─ Resolve iDW file and prepare weights ─────────────────
  idw_layers <- character(0)
  if (!is.null(iDW_file)) {
    idw_layers <- ihydro_layers(iDW_file)$layer_name
  }
  idw_layers <- idw_layers[!idw_layers %in% c("weight_meta", "DEM_Extent")]
  missing_layers <- setdiff(weighting_scheme, idw_layers)
  missing_layers <- missing_layers[missing_layers != "lumped"]
  if (any(grepl("iFLO", weighting_scheme))) {
    layers_needed <- lapply(
      weighting_scheme[grepl("iFLO", weighting_scheme)],
      function(x) paste0(x, "_unn_group", unique(subb_ids$unn_group))
    )
    layers_needed <- unlist(layers_needed)

    missing_layers <- missing_layers[!missing_layers %in% c("iFLO", "HAiFLO")]
    missing_layers <- c(missing_layers, setdiff(layers_needed, idw_layers))
  }

  if (length(missing_layers) > 0L) {
    cli::cli_abort(c(
      "The following weighting layers are missing from iDW_file: ",
      "x" = "{.val {missing_layers}}"
    ))
  }

  # Identify numeric and categorical rasters from LOI metadata
  numb_rast <- loi_meta$loi_var_nms[loi_meta$loi_type == "num_rast"]
  cat_rast <- loi_meta$loi_var_nms[loi_meta$loi_type == "cat_rast"]

  # ─ Lumped medians and quantiles: catchment polygons + exactextractr ───────
  ws_lump <- NULL
  want_quant <- length(numb_rast) > 0L &&
    ("median" %in% loi_numeric_stats || !is.null(quantiles))

  if (want_quant) {
    if (verbose) {
      cli::cli_alert_info("Extracting lumped medians/quantiles over catchments.")
    }
    get_catchment(
      input = input,
      link_id = subb_ids$link_id,
      temp_dir = temp_dir,
      verbose = verbose,
      return = FALSE
    )

    if (is.null(n_batches)) {
      n_batches <- ceiling(nrow(subb_ids) / n_cores)
    } else {
      if (!is.numeric(n_batches)) {
        cli::cli_abort("{.arg n_batches} must be numeric.")
      }
      n_batches <- round(n_batches)
    }
    n_jobs <- max(1L, min(n_batches, nrow(subb_ids)))
    tl <- dplyr::arrange(subb_ids, USChnLn_To)$link_id
    tasks <- split(tl, rep(seq_len(n_jobs), length.out = length(tl)))
    q_args <- lapply(unname(tasks), function(x) {
      list(
        input_file = input_path,
        link_id = x,
        loi_path = loi_rast_src,
        numb_rast = numb_rast,
        median = "median" %in% loi_numeric_stats,
        quantiles = quantiles,
        mem_fraction = mem_fraction,
        n_cores = n_cores
      )
    })
    q_vals <- list()
    .run_rolling(
      q_args,
      fun = .extract_lumped_quantiles,
      n_workers = n_cores,
      on_value = function(v) q_vals[[length(q_vals) + 1L]] <<- v,
      packages = c("sf", "terra", "exactextractr", "ihydro")
    )
    ws_lump <- dplyr::bind_rows(q_vals)
  }

  # ─ All other statistics: additive sums per subbasin ───────────────────────
  if (verbose) {
    cli::cli_alert_info("Extracting attributes for each subbasin.")
  }
  main <- .catchment_attributes(
    db_fp = input_path,
    pairs = data.frame(
      target = as.character(subb_lookup$final_link_id),
      subbasin = as.character(subb_lookup$link_id)
    ),
    targets = data.frame(
      link_id = as.character(subb_ids$link_id),
      unn_group = as.character(subb_ids$unn_group)
    ),
    loi_path = loi_rast_src,
    idw_path = if (is.null(iDW_file)) NULL else iDW_file$outfile,
    numb = numb_rast,
    cat = cat_rast,
    weighting_scheme = weighting_scheme,
    loi_numeric_stats = loi_numeric_stats,
    template = read_ihydro(input, "dem_final"),
    temp_dir = temp_dir,
    mem_fraction = mem_fraction,
    n_cores = n_cores,
    verbose = verbose
  )

  result <- subb_ids |>
    dplyr::select(link_id, tidyselect::any_of(site_id_col))
  result$link_id <- as.character(result$link_id)
  if (!is.null(ws_lump) && nrow(ws_lump) > 0L) {
    result <- dplyr::left_join(result, ws_lump, by = "link_id")
  }
  result <- dplyr::left_join(result, main, by = "link_id")

  if (!is.null(out_filename)) {
    write.csv(
      result,
      out_filename,
      row.names = FALSE
    )
  }

  return(result)
}


#' Resolve LOI file to an ihydro object
#' @noRd
.resolve_loi <- function(input, loi_file) {
  if (is.null(loi_file)) {
    loi_file <- as.ihydro(input$outfile)
  } else if (inherits(loi_file, "ihydro")) {
    # already good
  } else {
    loi_file <- as.ihydro(loi_file)
  }
  if (!"loi_meta" %in% ihydro_layers(loi_file)$layer_name) {
    cli::cli_abort("No LOI data found in {.arg loi_file}.")
  }
  loi_file
}

#' Column label for a quantile, e.g. 0.25 -> "q25", 0.025 -> "q2.5"
#' @noRd
.quantile_label <- function(q) {
  paste0("q", formatC(q * 100, format = "fg", digits = 6, flag = "-") |> trimws())
}

#' Make sure LOI rasters sit on the DEM grid
#'
#' Returns `loi_path` unchanged when the LOI rasters already match the DEM
#' grid. When only the extent differs (same CRS, resolution and origin, e.g.
#' LOI files written by earlier versions of [process_loi()] for DEMs with
#' all-NA margins), the LOI layers are extended/cropped to the DEM and written
#' to a GeoTIFF in `temp_dir`, whose path is returned. Any other mismatch
#' aborts.
#' @noRd
.align_loi_to_dem <- function(loi_path, dem, temp_dir) {
  loi <- terra::rast(loi_path)

  same_grid <- isTRUE(terra::compareGeom(
    loi,
    dem,
    lyrs = FALSE,
    crs = TRUE,
    ext = TRUE,
    rowcol = TRUE,
    res = TRUE,
    stopOnError = FALSE,
    messages = FALSE
  ))
  if (same_grid) {
    return(loi_path)
  }

  tol <- min(terra::res(dem)) * 1e-6
  same_crs <- terra::same.crs(loi, dem)
  same_res <- all(abs(terra::res(loi) - terra::res(dem)) < tol)
  # origin can differ by a full cell and still be the same lattice
  orig_diff <- (terra::origin(loi) - terra::origin(dem)) %% terra::res(dem)
  orig_diff <- pmin(orig_diff, terra::res(dem) - orig_diff)
  same_origin <- all(orig_diff < tol)

  if (!(same_crs && same_res && same_origin)) {
    cli::cli_abort(c(
      "LOI rasters are not on the grid of {.val dem_final}.",
      "i" = "CRS match: {same_crs}; resolution match: {same_res}; origin match: {same_origin}.",
      "i" = "Re-create the LOI file with {.fun process_loi} using this {.arg input}."
    ))
  }

  out_fp <- file.path(temp_dir, paste0("loi_aligned_", basename(tempfile()), ".tif"))
  loi <- terra::crop(terra::extend(loi, dem), dem)
  terra::writeRaster(
    loi,
    out_fp,
    overwrite = TRUE,
    datatype = "FLT4S",
    gdal = "COMPRESS=NONE"
  )
  out_fp
}

#' Lumped medians and quantiles of numeric LOI layers for a set of targets
#'
#' Coverage-weighted quantiles of [exactextractr::exact_extract()] over each
#' target's catchment polygon (`Catchment_poly`). Medians and quantiles cannot
#' be pooled from subbasin summaries, so they need a pass over the catchment.
#' Each row is labelled with the polygon it was computed from.
#' @noRd
.extract_lumped_quantiles <- carrier::crate(
  function(
    input_file,
    link_id,
    loi_path,
    numb_rast,
    median = TRUE,
    quantiles = NULL,
    mem_fraction = 0.5,
    n_cores = 1L,
    progressor = NULL
  ) {
    rasts <- terra::subset(terra::rast(loi_path), numb_rast)

    catch <- sf::read_sf(
      input_file,
      query = ihydro:::.build_sql_in("Catchment_poly", "link_id", unique(link_id))
    )
    # A catchment stored as several rows (older caches): one row per link
    if (anyDuplicated(catch$link_id) > 0L) {
      catch <- dplyr::summarise(
        dplyr::group_by(catch, link_id),
        do_union = TRUE,
        .groups = "drop"
      )
    }

    fun <- c(if (median) "median", if (!is.null(quantiles)) "quantile")
    ee <- exactextractr::exact_extract(
      x = rasts,
      y = catch,
      fun = fun,
      quantiles = quantiles,
      default_value = NA_real_,
      max_cells_in_memory = ihydro:::.max_cells_in_memory_helper(
        mem_fraction = mem_fraction,
        n_cores = n_cores
      ),
      progress = FALSE,
      force_df = TRUE,
      full_colnames = TRUE
    )

    # exactextractr truncates quantile labels (0.025 -> "q02"), so name the
    # columns by position: medians first, then one block per quantile with
    # one column per layer.
    lyr <- names(rasts)
    nms <- c(
      if (median) paste0(lyr, "_lumped_median"),
      if (!is.null(quantiles)) {
        paste0(
          rep(lyr, times = length(quantiles)),
          "_lumped_",
          rep(ihydro:::.quantile_label(quantiles), each = length(lyr))
        )
      }
    )
    if (length(nms) != ncol(ee)) {
      stop("Unexpected number of columns returned by exact_extract().")
    }
    names(ee) <- nms
    # per layer: median, then quantiles
    ord <- unlist(lapply(lyr, function(v) nms[startsWith(nms, paste0(v, "_lumped_"))]))
    ee <- ee[, unique(ord), drop = FALSE]

    if (!is.null(progressor)) {
      progressor()
    }

    tibble::as_tibble(cbind(
      data.frame(link_id = as.character(catch$link_id)),
      ee
    ))
  }
)
