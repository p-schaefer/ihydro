#' Extract a table layer from an ihydro GeoPackage, returning a tibble
#' @noRd
.ihydro_extract_tbl <- function(x, layer, collect) {
  .check_ihydro(x)
  .check_ihydro_layer(x, layer)
  con <- DBI::dbConnect(RSQLite::SQLite(), x$outfile)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  out <- dplyr::tbl(con, layer)

  if (collect) {
    out <- dplyr::collect(out)
  }

  return(out)
}

#' Extract a raster layer from an ihydro GeoPackage, returning a SpatRaster
#' @noRd
.ihydro_extract_rast <- function(x, layer) {
  .check_ihydro(x)
  .check_ihydro_layer(x, layer)

  out <- lapply(layer, function(lyr) terra::rast(x$outfile, lyr))
  out <- terra::rast(out)

  return(out)
}

#' Validate that an object is class ihydro
#' @noRd
.check_ihydro <- function(x, arg = deparse(substitute(x))) {
  if (!inherits(x, "ihydro")) {
    cli::cli_abort("{.arg {arg}} must be of class {.cls ihydro}.")
  }
  if (!file.exists(x$outfile)) {
    cli::cli_abort("GeoPackage file not found at {.path {x$outfile}}.")
  }
  invisible(x)
}

#' Validate that ihydro layers exist
#' @noRd
.check_ihydro_layer <- function(x, layer) {
  .check_ihydro(x)
  layer_list <- ihydro_layers(x)
  missing <- layer[!layer %in% layer_list$layer_name]
  if (length(missing) > 0) {
    if (all(missing == "site_id_col")) {
      return(invisible(x))
    } else {
      cli::cli_abort(
        "{.qty {length(missing)}} Layer{?s} {.val {missing}} not found in ihydro object"
      )
    }
  }
  invisible(x)
}

# ── Argument checks ───────────────────────────────────────────────────────────

#' Check that an argument is `TRUE` or `FALSE`
#' @noRd
.check_flag <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!is.logical(x)) {
    cli::cli_abort(
      "{.arg {arg}} must be {.code TRUE} or {.code FALSE}.",
      call = call
    )
  }
  invisible(x)
}

#' Check that an argument is numeric, if it is given
#' @noRd
.check_numeric_or_null <- function(
  x,
  arg = rlang::caller_arg(x),
  call = rlang::caller_env()
) {
  if (!is.null(x) && !is.numeric(x)) {
    cli::cli_abort("{.arg {arg}} must be numeric.", call = call)
  }
  invisible(x)
}

#' Check the path of a GeoPackage to write
#'
#' @param new If `TRUE`, the file must not exist yet.
#' @noRd
.check_gpkg_path <- function(
  path,
  new = FALSE,
  arg = rlang::caller_arg(path),
  call = rlang::caller_env()
) {
  if (!grepl("\\.gpkg$", path)) {
    cli::cli_abort("{.arg {arg}} must end in {.val .gpkg}.", call = call)
  }
  if (new && file.exists(path)) {
    cli::cli_abort("{.arg {arg}} already exists.", call = call)
  }
  invisible(path)
}

#' Print a progress message when `verbose`
#'
#' @param msg A message for [cli::cli_alert_info()]; `{}` expressions are
#'   evaluated where `.say()` is called.
#' @noRd
.say <- function(verbose, msg, .envir = parent.frame()) {
  if (verbose) {
    cli::cli_alert_info(msg, .envir = .envir)
  }
  invisible(NULL)
}

# ── Reading and writing the GeoPackage ───────────────────────────────────────

#' Read the site_id_col metadata from the database
#' @noRd
.read_site_id_col <- function(db_fp) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  dplyr::collect(dplyr::tbl(con, "site_id_col"))$site_id_col
}

#' Read the link attributes, with IDs as text
#'
#' @param input An `ihydro` object.
#' @param site_id_col Name of the site ID column.
#' @return `stream_links_attr` with `link_id` and the site ID as text (see
#'   `.link_id_chr()`), and `NA` for links without a site.
#' @noRd
.read_link_attrs <- function(input, site_id_col) {
  read_ihydro(input, "stream_links_attr") |>
    dplyr::mutate(
      dplyr::across(
        c(link_id, tidyselect::any_of(site_id_col)),
        .link_id_chr
      ),
      dplyr::across(
        tidyselect::any_of(site_id_col),
        ~ dplyr::na_if(., "")
      )
    )
}

#' Write a table to the GeoPackage, replacing it if it exists
#'
#' The connection is opened for this one write and closed again, so that none
#' is held while other functions (or GDAL) write to the file.
#' @noRd
.write_table <- function(db_fp, x, name, indexes = NULL, unique_indexes = NULL) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  dplyr::copy_to(
    con,
    x,
    name,
    overwrite = TRUE,
    temporary = FALSE,
    indexes = indexes,
    unique_indexes = unique_indexes,
    analyze = TRUE,
    in_transaction = TRUE
  )
  invisible(NULL)
}

#' Write a vector layer to the GeoPackage
#'
#' @param x `sf` object.
#' @param layer Name of the layer; an existing layer is replaced.
#' @noRd
.write_layer <- function(db_fp, x, layer) {
  sf::write_sf(x, db_fp, layer = layer, delete_layer = TRUE, append = TRUE)
  invisible(NULL)
}

#' A geometry that only carries a CRS
#'
#' `.process_input()` projects its input to the CRS of `align_to`. This gives
#' it something to align with when only the CRS is known.
#' @param crs A CRS (anything [terra::vect()] accepts).
#' @param lines If `TRUE`, a line; otherwise a polygon.
#' @return `SpatVector`.
#' @noRd
.crs_template <- function(crs, lines = FALSE) {
  template <- terra::vect("POLYGON ((0 -5, 10 0, 10 -10, 0 -5))", crs = crs)
  if (lines) terra::as.lines(template) else template
}

#' Link IDs as text
#'
#' `as.character()` writes some whole numbers in scientific notation
#' (`as.character(100000)` is `"1e+05"`), which does not match the same ID
#' written by SQLite or GDAL (`"100000"`). Whole numbers are written in full
#' here; every other value is as `as.character()` gives it (`10.1` is
#' `"10.1"`). Text is returned unchanged.
#'
#' @param x Link IDs (numeric or character), or any other ID column.
#' @return Character vector.
#' @noRd
.link_id_chr <- function(x) {
  if (!is.numeric(x)) {
    return(as.character(x))
  }
  out <- as.character(x)
  whole <- is.finite(x) & x == round(x)
  out[whole] <- sprintf("%.0f", x[whole])
  out
}

#' Resolve target link IDs from sample points and/or link IDs
#'
#' @param db_fp Path of the GeoPackage, or an `ihydro` object.
#' @param sample_points Site IDs, or `NULL`.
#' @param link_id Link IDs, or `NULL`.
#' @return A tibble of the targets (`link_id` as text, and the site ID
#'   column): all links if neither argument is given, otherwise the links of
#'   either. Requested targets that are not in the network give a warning, or
#'   an error if none is.
#' @noRd
.resolve_targets <- function(
  db_fp,
  sample_points = NULL,
  link_id = NULL
) {
  if (is.character(db_fp)) {
    db_fp <- as_ihydro(db_fp)
  }
  site_id_col <- read_ihydro(db_fp, "site_id_col")$site_id_col
  all_points <- .read_link_attrs(db_fp, site_id_col)

  sample_points <- .link_id_chr(sample_points)
  link_id <- .link_id_chr(link_id)

  # When neither filter is provided, return all link_ids

  if (length(sample_points) == 0 && length(link_id) == 0) {
    target_ids <- all_points |>
      tibble::as_tibble() |>
      dplyr::select(link_id, tidyselect::any_of(site_id_col))
  } else {
    parts <- list()

    if (site_id_col != "link_id" && length(sample_points) > 0) {
      parts[[1]] <- all_points |>
        tibble::as_tibble() |>
        dplyr::select(link_id, tidyselect::any_of(site_id_col)) |>
        dplyr::filter(!!rlang::sym(site_id_col) %in% sample_points)
    }

    if (length(link_id) > 0) {
      link_id_sel <- link_id
      parts[[length(parts) + 1]] <- all_points |>
        tibble::as_tibble() |>
        dplyr::select(link_id, tidyselect::any_of(site_id_col)) |>
        dplyr::filter(link_id %in% link_id_sel)
    }

    target_ids <- dplyr::bind_rows(parts)
  }

  target_ids <- dplyr::distinct(target_ids)

  # Requested targets that are not in the network. They used to be dropped
  # without a message, and a request with none left failed later on with an
  # error about the database.
  known_sites <- if (site_id_col != "link_id") {
    all_points[[site_id_col]]
  } else {
    character(0)
  }
  unknown <- c(
    "{.arg sample_points}" = list(setdiff(sample_points, known_sites)),
    "{.arg link_id}" = list(setdiff(link_id, all_points$link_id))
  )
  unknown <- unknown[lengths(unknown) > 0L]
  if (length(unknown) > 0L) {
    details <- vapply(
      names(unknown),
      function(arg) {
        ids <- unknown[[arg]]
        shown <- paste0('"', utils::head(ids, 10), '"', collapse = ", ")
        paste0(arg, ": ", shown, if (length(ids) > 10L) ", ..." else "")
      },
      character(1)
    )
    names(details) <- rep("x", length(details))
    if (nrow(target_ids) == 0L) {
      cli::cli_abort(c(
        "None of the requested targets are in the stream network.",
        details
      ))
    }
    cli::cli_warn(c(
      "Some of the requested targets are not in the stream network, and are left out.",
      details
    ))
  }

  dplyr::mutate(target_ids, link_id = .link_id_chr(link_id))
}

#' Build a SQL IN-clause query for reading from gpkg
#' @noRd
.build_sql_in <- function(table, column, values) {
  vals <- paste0("'", values, "'", collapse = ", ")
  paste0(
    "SELECT `link_id`, `geom` FROM `",
    table,
    "` WHERE (`",
    column,
    "` IN (",
    vals,
    "))"
  )
}

# ── GPKG layer helpers ────────────────────────────────────────────────────────

#' Index `link_id` of GeoPackage layers
#'
#' `sf::write_sf()` indexes no attribute column, so a lookup by `link_id`
#' would otherwise read every row's geometry. Layers that do not exist are
#' skipped; existing indexes are kept, and later appends keep them current.
#' @noRd
.index_link_id <- function(db_fp, layers) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  for (lyr in intersect(layers, DBI::dbListTables(con))) {
    DBI::dbExecute(
      con,
      sprintf(
        'CREATE INDEX IF NOT EXISTS "%s_link_id" ON "%s"(link_id)',
        lyr,
        lyr
      )
    )
  }
  invisible(NULL)
}

#' Declared geometry type of a GeoPackage layer (`NA` if absent)
#' @noRd
.gpkg_geom_type <- function(db_fp, layer) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  out <- DBI::dbGetQuery(
    con,
    "SELECT geometry_type_name FROM gpkg_geometry_columns WHERE table_name = ?",
    params = list(layer)
  )
  if (nrow(out) == 0L) NA_character_ else toupper(out[[1]][[1]])
}

# ── Tables written from a query ──────────────────────────────────────────────

#' Write the result of a database query as a table with declared column types
#'
#' `dplyr::compute()` and `dplyr::copy_to()` create the table from the query
#' (`CREATE TABLE ... AS SELECT`), and SQLite then gives a computed column no
#' type. Values are read back correctly, but GDAL reports
#' `Field format '' not supported` whenever it lists the layers of the
#' GeoPackage (`sf::st_layers()`, QGIS). Here the table is created with its
#' types first, and the query is inserted into it.
#'
#' @param con A DBI connection to the GeoPackage.
#' @param query A lazy table (`dplyr::tbl()`) on `con`.
#' @param name Name of the table. Replaced if it exists.
#' @param types Named character vector: SQLite type (`"TEXT"`, `"REAL"`,
#'   `"INTEGER"`) of each column, in the order the columns are written. The
#'   query must have exactly these columns.
#' @param indexes Columns to index (one index per column).
#' @return `name`, invisibly.
#' @noRd
.write_query_table <- function(con, query, name, types, indexes = character()) {
  stopifnot(setequal(colnames(query), names(types)))
  quote_id <- function(x) as.character(DBI::dbQuoteIdentifier(con, x))
  cols <- quote_id(names(types))
  table <- quote_id(name)
  select_sql <- dbplyr::sql_render(
    dplyr::select(query, dplyr::all_of(names(types)))
  )

  DBI::dbWithTransaction(con, {
    DBI::dbExecute(con, paste0("DROP TABLE IF EXISTS ", table))
    DBI::dbExecute(
      con,
      paste0(
        "CREATE TABLE ", table, " (",
        paste(cols, types, collapse = ", "),
        ")"
      )
    )
    DBI::dbExecute(
      con,
      paste0(
        "INSERT INTO ", table, " (", paste(cols, collapse = ", "), ") ",
        select_sql
      )
    )
    for (column in indexes) {
      DBI::dbExecute(
        con,
        paste0(
          "CREATE INDEX ", quote_id(paste0(name, "_", column)),
          " ON ", table, " (", quote_id(column), ")"
        )
      )
    }
  })
  DBI::dbExecute(con, paste0("ANALYZE ", table))
  invisible(name)
}

# ── Rasters for WhiteboxTools ────────────────────────────────────────────────

#' The NoData value of rasters written for WhiteboxTools
#'
#' The value WhiteboxTools itself writes in its outputs.
#' @noRd
.wbt_nodata <- -32768

#' Write a raster that WhiteboxTools will read
#'
#' terra writes the `NA` cells of a float raster as NaN. For a raster held in
#' memory it also records NaN as the file's NoData value, but for a raster
#' read from a file (any large one) it records none. WhiteboxTools then takes
#' the NaN cells for data: depressions are breached into them, and flow
#' directions and accumulation are computed across them. So `NA` is always
#' written as a number here, and recorded as the NoData value.
#'
#' @param x `SpatRaster`.
#' @param filename Path of the GeoTIFF to write (overwritten if it exists).
#' @param datatype,gdal Passed to [terra::writeRaster()].
#' @return The written raster, invisibly.
#' @noRd
.write_wbt_raster <- function(x, filename, datatype = "FLT4S", gdal = NULL) {
  terra::writeRaster(
    x,
    filename,
    overwrite = TRUE,
    datatype = datatype,
    NAflag = .wbt_nodata,
    gdal = gdal
  )
}

#' Stop if the conditioned DEM lost the NA cells of the input DEM
#'
#' `dem_final.tif` must have a finite value in every cell of `dem_raw.tif`
#' that has one, and `NA` in every other cell. It does not when WhiteboxTools
#' did not recognise the NoData cells (see `.write_wbt_raster()`) or gave a
#' cell an elevation that is not finite, and every layer derived from it
#' would then be wrong.
#' @param temp_dir Folder of `dem_raw.tif` and `dem_final.tif`.
#' @noRd
.check_dem_nodata <- function(temp_dir) {
  raw <- terra::rast(file.path(temp_dir, "dem_raw.tif"))
  final <- terra::rast(file.path(temp_dir, "dem_final.tif"))
  n_wrong <- terra::global(is.na(raw) == is.finite(final), "sum")[[1]]
  if (!isTRUE(n_wrong == 0)) {
    cli::cli_abort(c(
      "The conditioned DEM does not have the NA cells of {.arg dem}.",
      "x" = "{n_wrong} cell{?s} {?is/are} NA in one and not in the other, or not finite.",
      "i" = "WhiteboxTools did not recognise the NoData cells of the DEM, or gave cells an elevation that is not finite. Please report this."
    ))
  }
  invisible(NULL)
}

#' The NoData regions of a DEM that are enclosed by cells with elevation
#'
#' A cell without elevation is an edge of the DEM to every step that follows:
#' the stream burn, the depression correction and the flow directions all let
#' the flow end there. Around a DEM cut to a study area that is intended.
#' Inside it (a lake without elevation, a gap in the data) the region is an
#' outlet in the middle of the DEM.
#'
#' The regions are the NoData cells joined to their neighbours (in all 8
#' directions). Those that reach the edge of the raster are the outside of
#' the DEM; the others are enclosed.
#'
#' @param dem `SpatRaster`.
#' @return A data frame with one row per enclosed region, the largest first:
#'   its number of `cells`, and the mean `x` and `y` of their centres.
#' @noRd
.enclosed_nodata <- function(dem) {
  none <- data.frame(cells = integer(0), x = numeric(0), y = numeric(0))
  if (terra::global(dem, "isNA")[[1]] == 0) {
    return(none)
  }
  regions <- terra::patches(terra::ifel(is.na(dem), 1, NA), directions = 8)
  outside <- unique(c(
    terra::values(regions, row = 1, nrows = 1),
    terra::values(regions, row = terra::nrow(regions), nrows = 1),
    terra::values(regions, col = 1, ncols = 1),
    terra::values(regions, col = terra::ncol(regions), ncols = 1)
  ))
  outside <- outside[!is.na(outside)]
  if (length(outside) > 0L) {
    regions <- terra::classify(regions, cbind(outside, NA_real_))
  }
  cells <- terra::as.data.frame(regions, xy = TRUE, na.rm = TRUE)
  if (nrow(cells) == 0L) {
    return(none)
  }
  region <- cells[[3]]
  out <- data.frame(
    cells = as.integer(tapply(region, region, length)),
    x = as.numeric(tapply(cells$x, region, mean)),
    y = as.numeric(tapply(cells$y, region, mean))
  )
  out <- out[order(-out$cells, out$x, out$y), ]
  rownames(out) <- NULL
  out
}

#' Warn about the enclosed NoData regions of the DEM
#'
#' The warning has the class `ihydro_enclosed_nodata`. Nothing is changed:
#' what to do with a region is for the user to decide.
#' @param regions Result of `.enclosed_nodata()`.
#' @param res Resolution of the DEM (for the digits of the coordinates).
#' @noRd
.warn_enclosed_nodata <- function(regions, res, call = rlang::caller_env()) {
  if (nrow(regions) == 0L) {
    return(invisible(NULL))
  }
  n_cells <- sum(regions$cells)
  number <- function(x, digits = 0) {
    formatC(x, format = "f", digits = digits, big.mark = ",")
  }
  digits <- if (min(res) < 1) 5 else 0
  shown <- utils::head(regions, 3)
  largest <- sprintf(
    "%s %s around x = %s, y = %s",
    number(shown$cells),
    ifelse(shown$cells == 1L, "cell", "cells"),
    formatC(shown$x, format = "f", digits = digits),
    formatC(shown$y, format = "f", digits = digits)
  )
  cli::cli_warn(
    c(
      "The DEM has {nrow(regions)} NoData region{?s} enclosed by cells with elevation ({number(n_cells)} {cli::qty(n_cells)}cell{?s}).",
      "!" = "Flow that reaches such a region ends there, as at the edge of the DEM: a channel beside it can drain into it, and the streams above it are not connected to the streams below it.",
      "i" = "{cli::qty(nrow(regions))}{?The region/The largest}: {largest}.",
      "i" = "The DEM is used as given. To let the flow cross a region (a lake without elevation), give its cells an elevation before {.fn process_flowdir}."
    ),
    class = "ihydro_enclosed_nodata",
    call = call
  )
}

# ── GPKG raster writer ────────────────────────────────────────────────────────

#' The NoData value of rasters written into a GeoPackage
#'
#' The lowest 32-bit float (about -3.4e38), computed exactly. The layers are
#' stored as 32-bit floats, so the value is stored without rounding, and no
#' real cell value comes near it.
#' @noRd
.gpkg_nodata <- -(2 - 2^-23) * 2^127

#' Write a SpatRaster layer into a GeoPackage
#' @noRd
.write_raster_gpkg <- function(
  x,
  filename,
  layer_name = NULL,
  na_val = .gpkg_nodata
) {
  if (is.null(layer_name)) {
    layer_name <- names(x)
  }

  x <- terra::subst(x, NA, na_val)
  terra::NAflag(x) <- na_val

  terra::writeRaster(
    x = x,
    filename = filename,
    NAflag = na_val,
    filetype = "GPKG",
    datatype = "FLT4S",
    gdal = c(
      "APPEND_SUBDATASET=YES",
      paste0("RASTER_TABLE=", layer_name),
      paste0("RASTER_IDENTIFIER=", layer_name),
      paste0("RASTER_DESCRIPTION=", layer_name),
      paste0("FIELD_NAME=", layer_name),
      paste0("UOM=", layer_name),
      paste0("QUANTITY_DEFINITION=", layer_name),
      "TILE_FORMAT=TIFF",
      # Cells are areas (AREA_OR_POINT=Area), as in the input DEM. GDAL's
      # default for GeoPackage, grid-value-is-center, tags the layers
      # AREA_OR_POINT=Point; rasters read back from the GeoPackage keep that
      # tag, and WhiteboxTools then writes vector coordinates half a cell off
      # the cell centres (see .lines_to_cell_centres()). Only the tag changes:
      # extent and values are the same.
      "GRID_CELL_ENCODING=grid-value-is-area",
      "METADATA_TABLES=YES"
    )
  )

  # Record the exact NoData value in the coverage metadata (GDAL's own entry
  # is not exact). Bound as a parameter: pasted into the SQL it would be
  # rounded to 7 significant digits.

  con <- DBI::dbConnect(RSQLite::SQLite(), filename)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  DBI::dbExecute(
    con,
    "UPDATE gpkg_2d_gridded_coverage_ancillary SET data_null = ? WHERE tile_matrix_set_name = ?",
    params = list(na_val, layer_name)
  )

  invisible(NULL)
}


# ── Temp-directory helper ─────────────────────────────────────────────────────

#' Ensure a temporary directory exists, return its normalised path
#'
#' The result carries `attr(, "created")`: `TRUE` if this call created the
#' folder. Only such folders are removed by `.cleanup_temp_dir()`, so a
#' `temp_dir` the caller passes in (or one created by an outer ihydro call) is
#' never deleted.
#' @noRd
.ensure_temp_dir <- function(temp_dir = NULL) {
  if (is.null(temp_dir)) {
    temp_dir <- tempfile()
  }
  created <- FALSE
  if (!dir.exists(temp_dir)) {
    dir.create(temp_dir, recursive = TRUE)
    created <- TRUE
  }
  out <- normalizePath(temp_dir)
  attr(out, "created") <- created
  out
}

#' Remove the files in a temporary folder, and keep the folder
#' @noRd
.clean_temp_files <- function(temp_dir) {
  files <- list.files(temp_dir, full.names = TRUE, recursive = TRUE)
  suppressWarnings(file.remove(files))
}

#' Remove a temporary folder if `.ensure_temp_dir()` created it
#' @noRd
.cleanup_temp_dir <- function(temp_dir) {
  if (isTRUE(attr(temp_dir, "created"))) {
    unlink(temp_dir, recursive = TRUE, force = TRUE)
  }
  invisible(NULL)
}

# ── Worker-count helper ──────────────────────────────────────────────────────

#' Determine the number of available workers from the current future plan
#' @noRd
.n_workers <- function() {
  n <- future::nbrOfWorkers()
  if (is.infinite(n)) {
    n <- future::availableCores(logical = FALSE)
  }
  max(n, 1L)
}


# ── Terra memory management helpers ──────────────────────────────────────────

#' Save current terraOptions and set per-worker memory limits
#'
#' Computes a safe per-worker memory cap based on total system RAM divided by
#' `n_cores`, then calls `terra::terraOptions()` with `memmax` and `memfrac`.
#' Returns the previous options so they can be restored later.
#'
#' @param n_cores Integer. Number of parallel workers sharing the machine.
#' @param temp_dir Character. Directory for terra temporary files.
#' @param verbose Logical. Forwarded to `terra::terraOptions(verbose = .)`.
#' @param mem_fraction Numeric (0, 1]. Fraction of total RAM available to all
#'   workers combined.  Defaults to 0.8 (80 %).
#'
#' @return A list of previous terraOptions, suitable for `.restore_terra_options()`.
#' @noRd
.set_terra_options <- function(
  n_cores = 1L,
  temp_dir = tempdir(),
  verbose = FALSE,
  mem_fraction = 0.5
) {
  old_opts <- terra::terraOptions(print = FALSE)

  total_target_frac <- mem_fraction
  per_worker_frac <- total_target_frac / max(1L, as.integer(n_cores))
  per_worker_frac <- max(0.05, min(total_target_frac, per_worker_frac))

  max_mem <- .avail_mem(
    n_cores = n_cores,
    mem_fraction = per_worker_frac,
    min_per_worker_gb = 2.5
  )

  progress <- 0

  terra::terraOptions(
    memmax = max_mem / 1024^3,
    memfrac = per_worker_frac,
    tempdir = temp_dir,
    verbose = verbose,
    progress = progress,
    parallel = n_cores == 1
  )

  old_opts
}

#' Restore terraOptions from a snapshot
#'
#' Safely restores options previously captured by `.set_terra_options()`,
#' filtering out read-only fields that `terraOptions()` does not accept as
#' inputs.
#'
#' @param old_opts List returned by `terra::terraOptions(print = FALSE)`.
#' @noRd
.restore_terra_options <- function(old_opts) {
  opts <- old_opts
  # Remove read-only / non-settable fields
  opts$metadata <- NULL
  opts$names <- NULL
  if (identical(opts$filetype, "")) {
    opts$filetype <- NULL
  }
  do.call(terra::terraOptions, opts)
}

#' Snapshot terra and whitebox options
#'
#' Use together with `.restore_tool_options()` in an `on.exit()` call so
#' functions that point terra's `tempdir` / whitebox's `wd` at a per-call
#' temporary directory leave the session's options as they found them.
#' @noRd
.snapshot_tool_options <- function() {
  # The raw `whitebox.*` options, not whitebox::wbt_options(), which reports
  # unset options as "" / NA. Writing those back is not a no-op: an unset
  # whitebox.verbose means interactive() (FALSE in scripts), while "" means
  # TRUE, so every later whitebox tool would print its elapsed time.
  opts <- options()
  list(
    terra = terra::terraOptions(print = FALSE),
    whitebox = opts[grepl("^whitebox\\.", names(opts))]
  )
}

#' Point WhiteboxTools and terra at a working directory until the caller exits
#'
#' WhiteboxTools then reads and writes files by name in `temp_dir`, and terra
#' puts its temporary files there. The options of both are put back as they
#' were when the calling function exits.
#'
#' @param temp_dir Working directory, or `NULL` to leave the directories as
#'   they are.
#' @param compress If given, whether WhiteboxTools compresses the rasters it
#'   writes.
#' @param frame The frame of the calling function.
#' @noRd
.local_tool_options <- function(
  temp_dir = NULL,
  compress = NULL,
  frame = parent.frame()
) {
  old <- .snapshot_tool_options()
  restore <- function() .restore_tool_options(old)
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = frame)

  whitebox::wbt_options(
    exe_path = whitebox::wbt_exe_path(),
    verbose = FALSE,
    wd = temp_dir,
    compress_rasters = compress
  )
  if (!is.null(temp_dir)) {
    terra::terraOptions(verbose = FALSE, tempdir = temp_dir)
  }
  invisible(NULL)
}

#' Restore options captured by `.snapshot_tool_options()`
#' @noRd
.restore_tool_options <- function(old) {
  try(.restore_terra_options(old$terra), silent = TRUE)
  # Set every whitebox.* option back to its old value, and unset (NULL) the
  # ones that were not set before
  now <- names(options())
  keys <- union(now[grepl("^whitebox\\.", now)], names(old$whitebox))
  restore <- stats::setNames(vector("list", length(keys)), keys)
  restore[names(old$whitebox)] <- old$whitebox
  try(options(restore), silent = TRUE)
  invisible(NULL)
}

#' Memory each worker may use: its share of `mem_fraction` of the RAM
#' @noRd
.avail_mem <- function(
  n_cores = 1L,
  mem_fraction = 0.5,
  min_per_worker_gb = 2.5
) {
  max_mem <- as.numeric(memuse::Sys.meminfo()$totalram) * mem_fraction
  max_mem <- max_mem / max(1L, as.integer(n_cores))
  max_mem <- max(min_per_worker_gb * 1024^3, max_mem) # enforce a minimum per-worker memory
  return(max_mem)
}


#' Number of raster cells a worker can hold in memory
#' @noRd
.max_cells_in_memory_helper <- function(
  n_cores = 1L,
  mem_fraction = 0.5,
  ncol = NULL
) {
  max_mem <- memuse::Sys.meminfo()$totalram * mem_fraction
  if (is.null(ncol)) {
    max_square <- memuse::howmany(max_mem)
  } else {
    max_square <- memuse::howmany(max_mem, ncol = ncol + 3)
    max_square[[2]] <- 1
  }

  max_cells_in_memory <- max_square[[1]] * max_square[[2]]
  max_cells_in_memory <- floor(max_cells_in_memory / n_cores)

  if (max_cells_in_memory >= .Machine$integer.max) {
    max_cells_in_memory <- .Machine$integer.max - 1
  }
  return(max_cells_in_memory)
}


#' Move stream lines from `wbt_raster_streams_to_vector()` onto cell centres
#'
#' For rasters tagged `AREA_OR_POINT=Point` (PixelIsPoint), WhiteboxTools
#' (2.4.0) writes the vertices of the vectorised streams half a cell off the
#' centres of the stream cells they trace (on the cell corners), so the lines
#' run beside the rasters and point layers. ihydro GeoPackages made before
#' rasters were written with `GRID_CELL_ENCODING=grid-value-is-area` (see
#' `.write_raster_gpkg()`) are tagged so. The shift back is found from the
#' data: the half-cell offset (from the raster's resolution) that puts the
#' most vertices on centres of stream cells of `streams`. Lines already on
#' cell centres, as from `Area` rasters, are returned unchanged.
#'
#' @param x `sf` lines read from `wbt_raster_streams_to_vector()`.
#' @param streams `SpatRaster` of the stream cells that were vectorised
#'   (stream cells non-zero, `NA` elsewhere).
#' @return `x`, shifted onto the cell centres.
#' @noRd
.lines_to_cell_centres <- function(x, streams) {
  xy <- unique(sf::st_coordinates(x)[, 1:2, drop = FALSE])
  if (nrow(xy) == 0L) {
    return(x)
  }
  h <- terra::res(streams) / 2
  shifts <- rbind(
    c(0, 0),
    c(-h[1], h[2]),
    c(h[1], -h[2]),
    c(-h[1], -h[2]),
    c(h[1], h[2])
  )
  on_stream_centre <- function(d) {
    p <- cbind(xy[, 1] + d[1], xy[, 2] + d[2])
    cell <- terra::cellFromXY(streams, p)
    ok <- !is.na(cell)
    if (!any(ok)) {
      return(0)
    }
    centre <- terra::xyFromCell(streams, cell[ok])
    v <- terra::extract(streams, cell[ok])[, 1]
    tol <- 1e-6 * min(h)
    sum(
      abs(centre[, 1] - p[ok, 1]) < tol &
        abs(centre[, 2] - p[ok, 2]) < tol &
        !is.na(v) & v != 0
    ) / nrow(xy)
  }
  d <- shifts[which.max(apply(shifts, 1, on_stream_centre)), ]
  if (all(d == 0)) {
    return(x)
  }
  crs <- sf::st_crs(x)
  sf::st_geometry(x) <- sf::st_geometry(x) + d
  sf::st_crs(x) <- crs
  x
}
