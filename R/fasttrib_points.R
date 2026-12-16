#' Summarise landscape layers over upstream catchments
#'
#' Computes landscape attributes for the catchments of links or sampling
#' points: summaries of the layers of interest (LOI) prepared by
#' [process_loi()], over the whole catchment (lumped) or weighted by the
#' inverse flow distance to the streams or to the outlet. Returns one row per
#' target, and can write the table to a CSV file.
#'
#' @details
#' The function
#' 1. checks the LOI layers against the DEM, and resolves the targets
#'    (`sample_points`, `link_id`);
#' 2. checks that the weights in `iDW_file` are those of the network and the
#'    targets, or computes them in a temporary file with [prep_weights()];
#' 3. sums the cell values (and weighted values) of every layer per subbasin,
#'    and adds them up over each target's upstream subbasins. Outlet-targeted
#'    weights (iFLO, HAiFLO) are processed one unnested group at a time, on
#'    the group's extent;
#' 4. only for lumped medians and quantiles: reads the catchment polygons
#'    ([get_catchment()]) and summarises them with
#'    [exactextractr::exact_extract()];
#' 5. joins the attributes with the target IDs.
#'
#' The work is spread over the workers of the current [future::plan()].
#'
#' @section Statistics:
#' Only cells where both the layer and the weight are present are used.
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
#' @section Lumped medians and quantiles:
#' They are computed with the coverage-weighted quantile of
#' [exactextractr::exact_extract()], which interpolates between the distinct
#' values found in a catchment. They are exact for continuous layers without
#' repeated values; otherwise they are accurate to within about one step
#' between adjacent distinct values (roughly 1/k of the layer's range for a
#' layer with k evenly spaced values). For layers with few distinct values (as
#' a rough guide, fewer than about 10) the result barely reflects how much of
#' the catchment each value covers. Such layers are better supplied to
#' [process_loi()] as `cat_inputs`, which gives the area proportion of each
#' value.
#'
#' @param input An `ihydro` object from [trace_flowpaths()] or
#'   [process_hydrology()].
#' @param out_filename Character, or `NULL` (default) for no file. Path of a
#'   CSV file to write the attributes to.
#' @param loi_file The layers of interest: an `ihydro` object or the path of
#'   a GeoPackage from [process_loi()]. `NULL` (default) for the layers stored
#'   in `input`.
#' @param loi_cols Character vector of the layers to summarise (`loi_var_nms`
#'   in the `loi_meta` table), or `NULL` (default) for all.
#' @param iDW_file The weights: an `ihydro` object or the path of a GeoPackage
#'   from [prep_weights()], made from the network of `input`; weights of another
#'   network are an error. With `NULL` (default), the weights needed for the
#'   targets are computed in a temporary file.
#' @param sample_points Character vector of site IDs (values of the
#'   `site_id_col` column given to [generate_vectors()]), or `NULL` (default).
#' @param link_id Character vector of link IDs, or `NULL` (default). With both
#'   `sample_points` and `link_id` `NULL`, all links are used; with both
#'   given, the links of either.
#' @param weighting_scheme Character vector. Any of `"lumped"`, `"iFLS"`,
#'   `"HAiFLS"`, `"iFLO"` and `"HAiFLO"`. Default: all of them.
#' @param loi_numeric_stats Character vector. The statistics of numeric
#'   layers: any of `"mean"`, `"sd"`, `"variance"`, `"median"`, `"min"`,
#'   `"max"` and `"sum"`. Default: all of them. `"median"`, `"min"` and
#'   `"max"` (and `quantiles`) are only returned for the `"lumped"` scheme.
#'   Categorical layers are always summarised as the proportion of each
#'   class, whatever this argument.
#' @param quantiles Numeric vector of probabilities in \[0, 1\], or `NULL`
#'   (default) for none. Lumped quantiles of numeric layers.
#' @param mem_fraction Numeric between 0.1 and 0.9. The share of the RAM the
#'   function may use. When several runs share a machine, give each a small
#'   share (e.g. 0.15). Default 0.5.
#' @param n_batches Integer, or `NULL` (default) for the number of targets
#'   divided by the number of workers. The number of tasks the lumped medians
#'   and quantiles are split into.
#' @param temp_dir Character, or `NULL` (default) for a new temporary
#'   directory. Directory for intermediate files. It is removed at the end
#'   only if this call created it.
#' @param verbose Logical. If `TRUE`, progress messages are printed. Default
#'   `FALSE`.
#' @param ... `inv_function`: the function of the flow distance that gives
#'   the weight, used when `iDW_file` is `NULL` (default
#'   `function(x) (x * 0.001 + 1)^-1`; see [prep_weights()]).
#'
#' @return A tibble with one row per target: `link_id`, the site ID column
#'   (if the network has sampling points), and one column per layer, weighting
#'   scheme and statistic, named
#' - `<layer>_<scheme>_<statistic>` for numeric layers, e.g.
#'   `slope_lumped_mean`, `slope_HAiFLO_sd`;
#' - `<layer>_lumped_q<100 * p>` for quantiles, e.g. `slope_lumped_q25`,
#'   `slope_lumped_q2.5`;
#' - `<class>_<scheme>_prop` for the classes of categorical layers, e.g.
#'   `LC_5_iFLS_prop`.
#'
#'   The table is also written to `out_filename`, if given.
#'
#' @seealso [process_loi()] and [prep_weights()] for the inputs,
#'   [get_catchment()] for the catchments, and
#'   `vignette("landscape-attributes")`.
#'
#' @examples
#' \dontrun{
#' # A stream network with sampling points, from the example data
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250,
#'   break_on_noSnap = FALSE
#' )
#'
#' # Layers of interest: slope (numeric) and land cover (categorical)
#' dem <- ex_data("elev_ned_30m.tif")
#' dem_fp <- tempfile(fileext = ".tif")
#' slope_fp <- tempfile(fileext = ".tif")
#' terra::writeRaster(dem, dem_fp)
#' whitebox::wbt_slope(dem = dem_fp, output = slope_fp)
#' # the layers are named, for readable column names (slope_lumped_mean, LC_1_...)
#' slope <- terra::rast(slope_fp)
#' names(slope) <- "slope"
#' landcover <- ex_data("landuse_r.tif")
#' names(landcover) <- "LC"
#' lc_fp <- tempfile(fileext = ".tif")
#' terra::writeRaster(landcover, lc_fp)
#'
#' loi <- process_loi(
#'   dem = dem,
#'   num_inputs = list(slope = slope),
#'   cat_inputs = list(landcover = lc_fp),
#'   output_filename = tempfile(fileext = ".gpkg")
#' )
#'
#' # Attributes of three sampling points
#' attributes <- fasttrib_points(
#'   input = hydro,
#'   out_filename = tempfile(fileext = ".csv"),
#'   loi_file = loi,
#'   sample_points = c("1", "25", "80"),
#'   weighting_scheme = c("lumped", "iFLS", "HAiFLO"),
#'   loi_numeric_stats = c("mean", "sd")
#' )
#'
#' attributes
#' }
#'
#' @export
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

  .check_flag(verbose)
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

  if (is.character(iDW_file)) {
    iDW_file <- as.ihydro(iDW_file) # a path, as `loi_file` may be
  }
  if (any(weighting_scheme != "lumped")) {
    if (is.null(iDW_file)) {
      iDW_file <- .temporary_weights(
        input,
        weighting_scheme = weighting_scheme[weighting_scheme != "lumped"],
        sample_points = sample_points,
        link_id = link_id,
        inv_function = list(...)$inv_function,
        temp_dir = temp_dir,
        verbose = verbose
      )
    } else {
      .check_ihydro(iDW_file)
      .check_weight_network(iDW_file, input, temp_dir)
    }
  }

  # ─ Configure external tools ───────────────────────
  .local_tool_options(temp_dir)
  .set_terra_options(n_cores = 1L, temp_dir = temp_dir, verbose = FALSE)

  # ─ The targets, and the subbasins upstream of each ────────────────────────
  target_ids <- .resolve_targets(
    db_fp = input_path,
    sample_points = sample_points,
    link_id = link_id
  )
  unnest_catchment <- read_ihydro(input, "unnest_catchment")
  site_id_col <- read_ihydro(input, "site_id_col")[[1]]

  # One row per target, with its unnested group. Links without length (a
  # single cell with no stream above it) are left out.
  targets <- read_ihydro(input, "stream_links_attr") |>
    dplyr::filter(link_lngth > 0) |>
    dplyr::filter(link_id %in% target_ids$link_id) |>
    dplyr::select(
      link_id,
      tidyselect::any_of(c(site_id_col, "USChnLn_To", "USChnLn_Fr"))
    ) |>
    dplyr::left_join(
      dplyr::mutate(unnest_catchment, link_id = as.character(link_id)),
      by = c("link_id")
    )
  targets <- targets[!is.na(targets$unn_group), ]

  upstream_subbasins <- read_ihydro(input, "us_flowpaths") |>
    dplyr::select(target = pour_point_id, subbasin = origin_link_id) |>
    dplyr::filter(target %in% targets$link_id)

  .check_weight_file(iDW_file, weighting_scheme, targets, input)

  numeric_layers <- loi_meta$loi_var_nms[loi_meta$loi_type == "num_rast"]
  categorical_layers <- loi_meta$loi_var_nms[loi_meta$loi_type == "cat_rast"]

  # ─ Lumped medians and quantiles: catchment polygons + exactextractr ───────
  lumped_quantiles <- NULL
  if (
    length(numeric_layers) > 0L &&
      ("median" %in% loi_numeric_stats || !is.null(quantiles))
  ) {
    .say(verbose, "Extracting lumped medians/quantiles over catchments.")
    lumped_quantiles <- .lumped_quantiles(
      input,
      targets = targets,
      loi_path = loi_rast_src,
      numeric_layers = numeric_layers,
      median = "median" %in% loi_numeric_stats,
      quantiles = quantiles,
      n_batches = n_batches,
      mem_fraction = mem_fraction,
      n_cores = n_cores,
      temp_dir = temp_dir,
      verbose = verbose
    )
  }

  # ─ All other statistics: additive sums per subbasin ───────────────────────
  .say(verbose, "Extracting attributes for each subbasin.")
  attributes <- .catchment_attributes(
    db_fp = input_path,
    pairs = data.frame(
      target = as.character(upstream_subbasins$target),
      subbasin = as.character(upstream_subbasins$subbasin)
    ),
    targets = data.frame(
      link_id = as.character(targets$link_id),
      unn_group = as.character(targets$unn_group)
    ),
    loi_path = loi_rast_src,
    idw_path = if (is.null(iDW_file)) NULL else iDW_file$outfile,
    numb = numeric_layers,
    cat = categorical_layers,
    weighting_scheme = weighting_scheme,
    loi_numeric_stats = loi_numeric_stats,
    template = read_ihydro(input, "dem_final"),
    temp_dir = temp_dir,
    mem_fraction = mem_fraction,
    n_cores = n_cores,
    verbose = verbose
  )

  result <- targets |>
    dplyr::select(link_id, tidyselect::any_of(site_id_col))
  result$link_id <- as.character(result$link_id)
  if (!is.null(lumped_quantiles) && nrow(lumped_quantiles) > 0L) {
    result <- dplyr::left_join(result, lumped_quantiles, by = "link_id")
  }
  result <- dplyr::left_join(result, attributes, by = "link_id")

  if (!is.null(out_filename)) {
    utils::write.csv(
      result,
      out_filename,
      row.names = FALSE
    )
  }

  return(result)
}


#' Check that a weight file was made from the network it is used with
#'
#' The weights are flow distances along one network: from another network, they
#' have the same layer names, and other values. Weight files made by ihydro
#' 0.2.2 and earlier do not say which network they are from, and are taken as
#' they are.
#'
#' @param iDW_file An `ihydro` object for the weight file.
#' @param input The `ihydro` object of the network.
#' @param temp_dir Folder for temporary files.
#' @noRd
.check_weight_network <- function(
  iDW_file,
  input,
  temp_dir = tempdir(),
  call = rlang::caller_env()
) {
  if (!"weight_meta" %in% ihydro_layers(iDW_file)$layer_name) {
    return(invisible(NULL))
  }
  made_from <- read_ihydro(iDW_file, "weight_meta")[["network_fingerprint"]]
  if (is.null(made_from) || identical(made_from, .network_fingerprint(input, temp_dir))) {
    return(invisible(NULL))
  }
  cli::cli_abort(
    c(
      "{.arg iDW_file} was made from another network than {.arg input}.",
      "x" = "Their flow directions or streams are not the same, so the weights do not fit {.arg input}.",
      "i" = "Run {.fn prep_weights} for {.arg input}, or use {.code iDW_file = NULL}."
    ),
    call = call
  )
}

#' Check that a weight file has the layers the targets need
#'
#' Stream-targeted weights (iFLS, HAiFLS) are one layer each. Outlet-targeted
#' weights (iFLO, HAiFLO) are one layer per unnested group, and hold the
#' weights of the targets [prep_weights()] was asked for, not of every
#' catchment in the group. (Weight files without `weight_targets`, from ihydro
#' 0.1.2 and earlier, hold whole groups.)
#'
#' @param iDW_file An `ihydro` object for the weight file, or `NULL` when only
#'   lumped attributes are asked for.
#' @param targets The targets (`link_id`, `unn_group`).
#' @param input The `ihydro` object of the network.
#' @noRd
.check_weight_file <- function(
  iDW_file,
  weighting_scheme,
  targets,
  input,
  call = rlang::caller_env()
) {
  outlet_schemes <- weighting_scheme[grepl("iFLO", weighting_scheme)]

  idw_layers <- character(0)
  if (!is.null(iDW_file)) {
    idw_layers <- ihydro_layers(iDW_file)$layer_name
  }
  has_weight_targets <- "weight_targets" %in% idw_layers
  idw_layers <- idw_layers[
    !idw_layers %in% c("weight_meta", "weight_targets", "DEM_Extent")
  ]

  missing_layers <- setdiff(weighting_scheme, idw_layers)
  missing_layers <- missing_layers[missing_layers != "lumped"]
  if (length(outlet_schemes) > 0L) {
    layers_needed <- unlist(lapply(
      outlet_schemes,
      function(scheme) paste0(scheme, "_unn_group", unique(targets$unn_group))
    ))
    missing_layers <- missing_layers[!missing_layers %in% c("iFLO", "HAiFLO")]
    missing_layers <- c(missing_layers, setdiff(layers_needed, idw_layers))
  }
  if (length(missing_layers) > 0L) {
    cli::cli_abort(
      c(
        "The following weighting layers are missing from iDW_file: ",
        "x" = "{.val {missing_layers}}"
      ),
      call = call
    )
  }

  if (length(outlet_schemes) > 0L && has_weight_targets) {
    weight_targets <- read_ihydro(iDW_file, "weight_targets")
    missing_targets <- setdiff(
      as.character(targets$link_id),
      as.character(weight_targets$link_id)
    )
    if (length(missing_targets) > 0L) {
      cli::cli_abort(
        c(
          "iDW_file has no iFLO/HAiFLO weights for {length(missing_targets)} target{?s}.",
          "x" = "link_id: {.val {utils::head(missing_targets, 10)}}{if (length(missing_targets) > 10) ', ...' else ''}",
          "i" = "Run {.fn prep_weights} for these targets, or use {.code iDW_file = NULL}."
        ),
        call = call
      )
    }

    # A target keeps its link ID when its sampling point is moved along the
    # link, but the weights are measured to where the point was
    if ("ID" %in% names(weight_targets)) {
      links <- read_ihydro(input, "stream_links_attr")
      outlet_now <- links$ID[match(targets$link_id, links$link_id)]
      outlet_then <- weight_targets$ID[match(targets$link_id, weight_targets$link_id)]
      moved <- targets$link_id[outlet_now != outlet_then]
      if (length(moved) > 0L) {
        cli::cli_abort(
          c(
            "The sampling points are not where they were when {.arg iDW_file} was made.",
            "x" = "{length(moved)} target{?s} moved: link_id {.val {utils::head(moved, 10)}}{if (length(moved) > 10) ', ...' else ''}.",
            "i" = "The iFLO/HAiFLO weights are distances to the old locations. Run {.fn prep_weights} again, or use {.code iDW_file = NULL}."
          ),
          call = call
        )
      }
    }
  }
  invisible(NULL)
}

#' Lumped medians and quantiles of the numeric layers for every target
#'
#' Medians and quantiles cannot be pooled from subbasin summaries, so they are
#' extracted over each target's catchment polygon (made and cached by
#' [get_catchment()]), in `n_batches` tasks.
#'
#' @param targets The targets (`link_id`, and `USChnLn_To` or, when
#'   [generate_vectors()] did not compute it, `USChnLn_Fr`).
#' @return A tibble with `link_id` and one column per layer and statistic.
#' @noRd
.lumped_quantiles <- function(
  input,
  targets,
  loi_path,
  numeric_layers,
  median,
  quantiles,
  n_batches,
  mem_fraction,
  n_cores,
  temp_dir,
  verbose,
  call = rlang::caller_env()
) {
  get_catchment(
    input = input,
    link_id = targets$link_id,
    temp_dir = temp_dir,
    verbose = verbose,
    return = FALSE
  )

  if (is.null(n_batches)) {
    n_batches <- ceiling(nrow(targets) / n_cores)
  } else {
    if (!is.numeric(n_batches)) {
      cli::cli_abort("{.arg n_batches} must be numeric.", call = call)
    }
    n_batches <- round(n_batches)
  }
  n_tasks <- max(1L, min(n_batches, nrow(targets)))

  # Targets are dealt out in order of the stream length above them (the
  # total, or the farthest channel when generate_vectors() did not compute
  # the total), so every task gets small and large catchments
  size <- if ("USChnLn_To" %in% names(targets)) "USChnLn_To" else "USChnLn_Fr"
  by_size <- targets$link_id[order(targets[[size]])]
  tasks <- split(by_size, rep(seq_len(n_tasks), length.out = length(by_size)))
  task_args <- lapply(unname(tasks), function(task_links) {
    list(
      input_file = input$outfile,
      link_id = task_links,
      loi_path = loi_path,
      numb_rast = numeric_layers,
      median = median,
      quantiles = quantiles,
      mem_fraction = mem_fraction,
      n_cores = n_cores
    )
  })

  results <- list()
  .run_rolling(
    task_args,
    fun = .extract_lumped_quantiles,
    n_workers = n_cores,
    on_value = function(value) results[[length(results) + 1L]] <<- value,
    packages = c("sf", "terra", "exactextractr", "ihydro")
  )
  dplyr::bind_rows(results)
}


#' Weights for the requested targets, in a temporary file
#'
#' Used when [fasttrib_points()] is called without `iDW_file`.
#'
#' @param inv_function The function of the flow distance that gives the
#'   weight, or `NULL` for the default of [prep_weights()].
#' @return An `ihydro` object for `temp_idw.gpkg` in `temp_dir`.
#' @noRd
.temporary_weights <- function(
  input,
  weighting_scheme,
  sample_points,
  link_id,
  inv_function,
  temp_dir,
  verbose
) {
  work_dir <- file.path(temp_dir, basename(tempfile()))
  dir.create(work_dir, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(work_dir, recursive = TRUE, force = TRUE), add = TRUE)

  if (is.null(inv_function)) {
    inv_function <- function(x) (x * 0.001 + 1)^-1
  } else {
    # A copy of the function made from its code: it is sent to every worker,
    # and must not take the environment it was written in along
    inv_function <- eval(parse(
      text = paste0(deparse(inv_function), collapse = "\n")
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

  prep_weights(
    input = input,
    output_filename = file.path(temp_dir, "temp_idw.gpkg"),
    weighting_scheme = weighting_scheme,
    sample_points = sample_points,
    link_id = link_id,
    temp_dir = work_dir,
    verbose = verbose,
    inv_function = inv_function
  )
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
    # A crate sees only base R and its arguments: reach ihydro's internal
    # helpers through its namespace (the worker loads ihydro)
    ns <- asNamespace("ihydro")
    rasts <- terra::subset(terra::rast(loi_path), numb_rast)

    catch <- sf::read_sf(
      input_file,
      query = ns$.build_sql_in("Catchment_poly", "link_id", unique(link_id))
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
      max_cells_in_memory = ns$.max_cells_in_memory_helper(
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
          rep(ns$.quantile_label(quantiles), each = length(lyr))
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
