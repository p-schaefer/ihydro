#' Prepare landscape layers of interest
#'
#' Brings landscape layers (layers of interest, LOI) onto the grid of the DEM
#' and stores them in a GeoPackage, ready to be summarised over catchments
#' with [fasttrib_points()]. Numeric and categorical layers, as rasters or
#' vectors, can be mixed.
#'
#' @details
#' Each input is projected to the CRS of the DEM, clipped to `clip_region`,
#' and aligned with the DEM cells:
#' - **Numeric layers** (`num_inputs`) keep their values. Rasters are
#'   resampled bilinearly; vectors are rasterised by the value of each chosen
#'   attribute.
#' - **Categorical layers** (`cat_inputs`) become one raster per class, with 1
#'   where the class is present. Rasters are resampled to the nearest
#'   neighbour; vectors are rasterised by the classes of each chosen
#'   attribute. The rasters are named `<variable>_<class>`.
#'
#' The variables of a raster are its layers, and keep their names. A
#' single-layer file whose layer has no name takes the name of the file (as
#' in [terra::rast()]): name the layer (`names(x) <- "slope"`) to get a
#' readable variable name, and readable column names from [fasttrib_points()].
#' The variables of a vector are the attributes chosen.
#'
#' Layers are processed in parallel over the workers of the current
#' [future::plan()], and then written to the GeoPackage one after the other.
#' The table `loi_meta` lists the layers written (`loi_var_nms`), the input
#' they came from (`loi_lyr_nms`) and whether they are numeric or categorical
#' (`loi_type`).
#'
#' @param input An `ihydro` object, or `NULL` (default). The layers are
#'   aligned with its `dem_final`, and written to its GeoPackage unless
#'   `output_filename` is given.
#' @param dem The DEM to align with, if `input` is `NULL`: a file path, or a
#'   `SpatRaster` or `PackedSpatRaster`.
#' @param clip_region Region to clip the layers to: a file path, or an `sf`,
#'   `SpatVector` or `SpatRaster`. `NULL` (default) for the extent of the DEM.
#' @param num_inputs Named list of numeric layers. Each element is a file path
#'   (`.tif` or `.shp`) or an `sf`, `SpatVector` or `SpatRaster`.
#' @param cat_inputs Named list of categorical layers, in the same forms.
#'   Names cannot be shared with `num_inputs`.
#' @param output_filename Character, or `NULL` (default) to write to the
#'   GeoPackage of `input`. Path of the GeoPackage to write; it must end in
#'   `.gpkg`. Needed if `input` is `NULL`.
#' @param variable_names Named list, or `NULL` (default) to use every layer or
#'   attribute of every input. For the inputs named in it, the layers (of
#'   rasters) or attributes (of vectors) to use.
#' @param return_products Logical. If `TRUE`, the processed layers are also
#'   returned in the result (`num_inputs` and `cat_inputs`, as `SpatRaster`s).
#'   Default `FALSE`.
#' @param temp_dir Character, or `NULL` (default) for a new temporary
#'   directory. Directory for intermediate files. It is removed at the end
#'   only if this call created it.
#' @param verbose Logical. If `TRUE`, progress messages are printed. Default
#'   `FALSE`.
#' @param overwrite Logical. If `TRUE` (default), layers that already exist
#'   in the GeoPackage are replaced.
#'
#' @return An `ihydro` object (`input`, or one for `output_filename`). Its
#'   GeoPackage gains one raster per layer, and the table `loi_meta`.
#'
#' @seealso [fasttrib_points()] to summarise the layers over catchments, and
#'   `vignette("landscape-attributes")`.
#'
#' @examples
#' \dontrun{
#' dem <- ex_data("elev_ned_30m.tif")
#'
#' # A numeric layer: slope, from the DEM. The layer of the file has no name,
#' # and would be named after the (temporary) file: name it
#' dem_fp <- tempfile(fileext = ".tif")
#' slope_fp <- tempfile(fileext = ".tif")
#' terra::writeRaster(dem, dem_fp)
#' whitebox::wbt_slope(dem = dem_fp, output = slope_fp)
#' slope <- terra::rast(slope_fp)
#' names(slope) <- "slope"
#'
#' # Categorical layers: a land cover raster and geology polygons
#' landcover <- ex_data("landuse_r.tif")
#' names(landcover) <- "LC"
#' lc_fp <- tempfile(fileext = ".tif")
#' terra::writeRaster(landcover, lc_fp)
#'
#' loi <- process_loi(
#'   dem = dem,
#'   num_inputs = list(slope = slope),
#'   cat_inputs = list(
#'     landcover = lc_fp,
#'     geology = ex_data("geology.shp")
#'   ),
#'   # of the geology polygons, use the attribute GEO_NAME only
#'   variable_names = list(geology = "GEO_NAME"),
#'   output_filename = tempfile(fileext = ".gpkg")
#' )
#'
#' ihydro_layers(loi)
#' read_ihydro(loi, "loi_meta")
#'
#' # A numeric layer keeps its values; a categorical layer has one raster per
#' # class, 1 where the class is present (here class 5 of the land cover)
#' old_par <- par(mfrow = c(1, 2))
#' terra::plot(read_ihydro(loi, "slope"), main = "slope")
#' terra::plot(read_ihydro(loi, "LC_5"), col = "darkgreen", legend = FALSE, main = "LC_5")
#' par(old_par)
#' }
#'
#' @export
process_loi <- function(
  input = NULL,
  dem = NULL,
  clip_region = NULL,
  num_inputs = list(),
  cat_inputs = list(),
  output_filename = NULL,
  variable_names = NULL,
  return_products = FALSE,
  temp_dir = NULL,
  verbose = FALSE,
  overwrite = TRUE
) {
  # ── Validation ──────────────────────────────────────────────────────────
  if (!is.null(input)) {
    .check_ihydro(input)
  }
  .check_flag(return_products)
  .check_flag(verbose)
  .check_flag(overwrite)

  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)

  .check_named_list(num_inputs)
  .check_named_list(cat_inputs)
  if (any(names(num_inputs) %in% names(cat_inputs))) {
    cli::cli_abort(
      "{.arg num_inputs} and {.arg cat_inputs} cannot share names."
    )
  }
  if (is.null(variable_names)) {
    .say(verbose, "No variables specified in 'variable_names'; all variables will be used.")
  }
  if (is.null(input) && is.null(dem)) {
    cli::cli_abort("Either {.arg input} or {.arg dem} must be specified.")
  }
  if (is.null(input) && is.null(output_filename)) {
    cli::cli_abort(
      "Either {.arg input} or {.arg output_filename} must be specified."
    )
  }

  if (!is.null(input) && is.null(output_filename)) {
    output_filename <- input$outfile
  }
  output_filename <- normalizePath(output_filename, mustWork = FALSE)
  .check_gpkg_path(output_filename)
  if (dirname(output_filename) == temp_dir) {
    cli::cli_abort("{.arg output_filename} must not be inside {.arg temp_dir}.")
  }

  dir.create(dirname(output_filename), showWarnings = FALSE, recursive = TRUE)

  .local_tool_options(temp_dir)

  # ── Prepare DEM ─────────────────────────────────────────────────────────
  .say(verbose, "Preparing DEM")
  if (!is.null(input)) {
    dem <- read_ihydro(input, "dem_final")
  } else {
    dem <- .process_input(dem, working_dir = temp_dir)
    if (!inherits(dem, "SpatRaster")) {
      cli::cli_abort("{.arg dem} must resolve to a {.cls SpatRaster}.")
    }
  }
  terra::writeRaster(
    dem,
    file.path(temp_dir, "dem_final.tif"),
    overwrite = TRUE,
    gdal = "COMPRESS=NONE",
    datatype = "FLT4S"
  )

  # Clip region
  if (is.null(clip_region)) {
    clip_region <- terra::clamp(dem, 1, 1)
    clip_region <- terra::as.polygons(clip_region)
  } else {
    clip_region <- .process_input(
      clip_region,
      working_dir = temp_dir,
      align_to = .crs_template(terra::crs(dem))
    )
  }
  terra::writeVector(
    clip_region,
    file.path(temp_dir, "clip_region.shp"),
    overwrite = TRUE
  )

  # ── Materialise inputs to disk ──────────────────────────────────────────
  num_inputs <- purrr::map(num_inputs, .materialise_input, temp_dir = temp_dir)
  cat_inputs <- purrr::map(cat_inputs, .materialise_input, temp_dir = temp_dir)

  all_names <- c(names(num_inputs), names(cat_inputs))
  all_inputs <- c(num_inputs, cat_inputs)
  all_types <- c(
    rep("num_rast", length(num_inputs)),
    rep("cat_rast", length(cat_inputs))
  )

  lyr_variables <- .loi_variables(all_inputs, variable_names)

  # ── Create gpkg if needed ───────────────────────────────────────────────
  if (!file.exists(output_filename)) {
    dem |>
      terra::ext() |>
      terra::as.polygons(crs = terra::crs(dem)) |>
      sf::st_as_sf() |>
      sf::write_sf(
        output_filename,
        layer = "DEM_Extent",
        append = TRUE,
        delete_layer = FALSE,
        delete_dsn = FALSE
      )
  }

  # ── Process LOI (parallel) ─────────────────────────────────────────────
  n_cores <- .n_workers()

  temp_dir_save <- file.path(temp_dir, basename(tempfile()))
  dir.create(temp_dir_save)

  .say(verbose, "Processing layers of interest (LOI) across {n_cores} cores")

  arg_list <- unlist(
    lapply(seq_along(all_names), function(i) {
      lapply(lyr_variables[[i]], function(lyr_nm) {
        list(
          lyr_nms = all_names[[i]],
          lyr = all_inputs[[i]],
          lyr_variables = lyr_nm,
          rln = all_types[[i]],
          temp_dir = temp_dir,
          temp_dir_save = temp_dir_save,
          output_filename = output_filename,
          overwrite = overwrite
        )
      })
    }),
    recursive = FALSE
  )

  progressr::handlers(progressr::handler_cli(
    format = "{cli::pb_bar} {cli::pb_percent} | {cli::pb_eta_str}"
  ))
  progressr::with_progress(enable = verbose, {
    p <- progressr::progressor(steps = length(arg_list))

    arg_list <- lapply(arg_list, function(args) {
      args$progressor <- p
      args
    })

    loi_futures <- lapply(arg_list, function(args) {
      future::futureCall(
        .process_single_loi_worker,
        args = args,
        seed = NULL,
        globals = c("args"),
        packages = c("sf", "terra", "ihydro")
      )
    })

    future_proc <- lapply(loi_futures, future::value)
  })

  # ── Write outputs to gpkg sequentially ──────────────────────────────────
  .say(verbose, "Writing outputs")
  for (file in list.files(temp_dir_save, "\\.tif$", full.names = TRUE)) {
    layer <- terra::rast(file)
    .say(verbose, "Writing: {names(layer)}")
    written <- try(.write_raster_gpkg(layer, output_filename), silent = TRUE)
    if (inherits(written, "try-error")) {
      msg <- attr(written, "condition")$message
      # terra reports these two for a layer that was written all the same
      if (!msg %in% c("stoi", "stol")) cli::cli_abort("{msg}")
    }
    file.remove(file)
  }

  # future_proc is now flat: one element per individual layer
  meta <- purrr::map_dfr(
    future_proc,
    ~ tibble::tibble(
      loi_lyr_nms = .x[["lyr_nms"]],
      loi_var_nms = .x[["lyr_variables"]],
      loi_type = .x[["rln"]]
    )
  )

  .say(verbose, "Saving metadata")
  .write_table(output_filename, meta, "loi_meta")
  .record_versions(output_filename, "process_loi")

  # ── Return ──────────────────────────────────────────────────────────────
  output <- if (is.null(input)) list(outfile = output_filename) else input

  if (return_products) {
    output <- c(.loi_products(meta, output_filename), output)
  }

  .clean_temp_files(temp_dir)
  structure(output, class = "ihydro")
}


# ── Internal helpers ──────────────────────────────────────────────────────────

#' Check that an argument is a list whose elements are named
#' @noRd
.check_named_list <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!inherits(x, "list")) {
    cli::cli_abort("{.arg {arg}} must be a named list.", call = call)
  }
  if (length(x) > 0 && is.null(names(x))) {
    cli::cli_abort("Objects in {.arg {arg}} must be named.", call = call)
  }
  invisible(x)
}

#' The variables to take from every LOI input
#'
#' @param inputs Named list of the inputs (file paths).
#' @param variable_names Named list of the variables asked for; inputs that
#'   are not in it give all of their variables.
#' @return Named list: for each input, the names of its layers (rasters) or
#'   attributes (vectors) to process.
#' @noRd
.loi_variables <- function(inputs, variable_names) {
  variables <- lapply(names(inputs), function(input_name) {
    # read for the names only: nothing is aligned or clipped here
    available <- names(.process_input(inputs[[input_name]]))
    requested <- variable_names[[input_name]]
    if (is.null(requested)) {
      return(available)
    }
    not_found <- setdiff(requested, available)
    if (length(not_found) > 0) {
      cli::cli_abort(
        "Variable(s) {.val {not_found}} not found in input {.val {input_name}}."
      )
    }
    requested
  })
  stats::setNames(variables, names(inputs))
}

#' The LOI layers of a GeoPackage, as returned with `return_products = TRUE`
#'
#' @param meta The `loi_meta` table.
#' @return List with `num_inputs` and `cat_inputs` (`SpatRaster`s of the
#'   numeric and of the categorical layers); a kind without layers is left
#'   out.
#' @noRd
.loi_products <- function(meta, output_filename) {
  layers_of <- function(loi_type) {
    layer_names <- meta$loi_var_nms[meta$loi_type == loi_type]
    if (length(layer_names) == 0L) {
      return(NULL)
    }
    terra::rast(lapply(layer_names, function(layer) {
      terra::rast(output_filename, lyrs = layer)
    }))
  }
  products <- list(
    num_inputs = layers_of("num_rast"),
    cat_inputs = layers_of("cat_rast")
  )
  products[!vapply(products, is.null, logical(1))]
}

#' Write in-memory R objects to disk so workers can read them
#' @noRd
.materialise_input <- function(x, temp_dir) {
  if (inherits(x, "character")) {
    return(x)
  }
  if (inherits(x, c("sf", "sfc", "sfg", "SpatVector"))) {
    fp <- file.path(temp_dir, paste0(basename(tempfile()), ".shp"))
    if (inherits(x, "SpatVector")) {
      x <- sf::st_as_sf(x)
    }
    sf::write_sf(x, fp)
    return(fp)
  }
  if (inherits(x, "SpatRaster")) {
    fp <- file.path(temp_dir, paste0(basename(tempfile()), ".tif"))
    terra::writeRaster(x, fp, datatype = "FLT4S")
    return(fp)
  }
  x
}

#' Worker function for processing a single LOI
#' @noRd
.process_single_loi_worker <- carrier::crate(
  function(
    lyr_nms,
    lyr,
    lyr_variables,
    rln,
    temp_dir,
    temp_dir_save,
    output_filename,
    overwrite,
    progressor = NULL
  ) {
    # A crate sees only base R and its arguments: reach ihydro's internal
    # helpers through its namespace (the worker loads ihydro)
    ns <- asNamespace("ihydro")
    temp_sub <- file.path(temp_dir, basename(tempfile()))
    dir.create(temp_sub)

    resample_method <- ifelse(grepl("num_rast", rln), "bilinear", "near")
    if (all(is.na(lyr_variables))) {
      lyr_variables <- NULL
    }

    suppressMessages(
      output <- ns$.process_input(
        input = unlist(lyr),
        input_variable_names = if (!is.null(lyr_variables)) {
          unlist(lyr_variables)
        } else {
          NULL
        },
        align_to = file.path(temp_dir, "dem_final.tif"),
        clip_region = file.path(temp_dir, "clip_region.shp"),
        resample_type = resample_method,
        working_dir = temp_sub
      )
    )

    # .process_input() crops to the bounding box of the clip region, which is
    # smaller than the DEM when the DEM has all-NA edge rows/columns. Restore
    # the DEM extent (cells outside the clip region stay NA) so every LOI layer
    # is on the DEM grid.
    dem <- terra::rast(file.path(temp_dir, "dem_final.tif"))
    if (!terra::compareGeom(output, dem, lyrs = FALSE, stopOnError = FALSE, messages = FALSE)) {
      lyr_names <- names(output)
      output <- terra::crop(terra::extend(output, dem), dem)
      names(output) <- lyr_names
    }

    output <- terra::split(output, names(output))
    names(output) <- sapply(output, names)

    for (nm in names(output)) {
      terra::writeRaster(
        output[[nm]],
        file.path(temp_dir_save, paste0(names(output[[nm]]), ".tif")),
        datatype = "FLT4S",
        todisk = TRUE,
        overwrite = TRUE,
        gdal = "COMPRESS=NONE"
      )
    }

    unlink(temp_sub, recursive = TRUE, force = TRUE)

    if (!is.null(progressor)) {
      progressor()
    }

    list(
      lyr_nms = lyr_nms,
      lyr_variables = sapply(output, names),
      rln = rln
    )
  }
)
