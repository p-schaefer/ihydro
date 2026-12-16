# ── Metadata: how the layers of a GeoPackage were made ───────────────────────
#
# Every step stores its settings beside its layers (`flowdir_settings`,
# `pdist_settings`, `weight_meta`) and the versions that ran it
# (`ihydro_versions`). GeoPackages are shared, so nothing about the user's
# computer is stored: of an input file, only its name is.

#' The settings of a run, as a table for the GeoPackage
#' @param settings Named list; `NULL` elements are left out.
#' @return `data.frame(setting, value)`, the values as text.
#' @noRd
.settings_table <- function(settings) {
  settings <- settings[!vapply(settings, is.null, logical(1))]
  data.frame(
    setting = names(settings),
    value = vapply(settings, function(x) paste(format(x, digits = 15), collapse = " "), character(1)),
    row.names = NULL
  )
}

#' What an input was given as
#'
#' @param x An input: a file path, an R object, or `NULL`.
#' @return The name of the file without its folder, the class of the object in
#'   angle brackets (`"<sf>"`), or `NULL`.
#' @noRd
.input_name <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  if (is.character(x)) basename(x) else paste0("<", class(x)[1], ">")
}

#' The code of a function given as an argument
#'
#' @param expr What was written in the call (`substitute()` of the argument).
#' @param fun The function.
#' @return One string of R code: the function as it was written in the call, or
#'   for a function given by name, its code with what was written as a comment
#'   above it.
#' @noRd
.function_code <- function(expr, fun) {
  code <- function(x) paste(deparse(x), collapse = "\n")
  if (is.function(expr) || (is.call(expr) && identical(expr[[1]], as.name("function")))) {
    return(code(expr))
  }
  paste0("# ", paste(deparse(expr), collapse = " "), "\n", code(fun))
}

# ── Versions ─────────────────────────────────────────────────────────────────

#' Record the versions of ihydro and WhiteboxTools that ran a step
#'
#' In the table `ihydro_versions`, with one row per step. A step can be run
#' again on its own, and by a later version: it then replaces its row, as it
#' replaces its layers.
#'
#' @param db_fp Path of the GeoPackage the step wrote to.
#' @param step Name of the function.
#' @param whitebox Whether the step runs WhiteboxTools.
#' @noRd
.record_versions <- function(db_fp, step, whitebox = FALSE) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  DBI::dbExecute(
    con,
    "CREATE TABLE IF NOT EXISTS ihydro_versions (step TEXT PRIMARY KEY, ihydro TEXT, whitebox_tools TEXT)"
  )
  DBI::dbExecute(
    con,
    "INSERT OR REPLACE INTO ihydro_versions (step, ihydro, whitebox_tools) VALUES (?, ?, ?)",
    params = list(
      step,
      as.character(utils::packageVersion("ihydro")),
      if (whitebox) .whitebox_version() else NA_character_
    )
  )
  invisible(NULL)
}

#' The version of WhiteboxTools (`NA` if it does not say)
#' @noRd
.whitebox_version <- function() {
  .local_tool_options() # not to print it
  out <- as.character(tryCatch(whitebox::wbt_version(), error = function(e) NULL))
  version <- regmatches(out, regexpr("(?<=\\bv)[0-9]+([.][0-9]+)+", out, perl = TRUE))
  if (length(version) == 0L) NA_character_ else version[1]
}

# ── Which network ────────────────────────────────────────────────────────────

#' A fingerprint of flow directions and streams
#'
#' Two networks have the same fingerprint when every cell has the same flow
#' direction in both, and the same cells are streams. That is what flow
#' distances depend on, and so the weights of [prep_weights()]. The sampling
#' points, and the links that are split at them, are not part of it.
#'
#' The cells are hashed as plain bytes in cell order, not as R objects, so the
#' fingerprint does not change with the platform, the version of R, or how
#' much of the rasters is read at a time.
#'
#' @param d8,streams `SpatRaster`s on the same grid: the D8 pointer, and the
#'   streams (positive = stream).
#' @param temp_dir Folder for a temporary file, of two bytes per cell.
#' @param block_cells How many cells to read at a time, about.
#' @return A string of 12 letters.
#' @noRd
.flow_fingerprint <- function(d8, streams, temp_dir = tempdir(), block_cells = 5e6) {
  fp <- tempfile(tmpdir = temp_dir)
  on.exit(unlink(fp), add = TRUE)
  con <- file(fp, "wb")
  tryCatch(
    {
      n_rows <- terra::nrow(d8)
      block_rows <- max(1, floor(block_cells / terra::ncol(d8)))
      for (row in seq(1, n_rows, by = block_rows)) {
        rows <- min(block_rows, n_rows - row + 1)
        direction <- terra::values(d8, mat = FALSE, row = row, nrows = rows)
        stream <- terra::values(streams, mat = FALSE, row = row, nrows = rows)
        direction[is.na(direction)] <- 255 # no D8 pointer value is that high
        # two bytes per cell, one cell after the other
        writeBin(
          as.vector(rbind(as.raw(direction), as.raw(!is.na(stream) & stream > 0))),
          con
        )
      }
    },
    finally = close(con)
  )
  .file_id(fp)
}

#' The fingerprint of the network of an ihydro object
#'
#' As [process_flowdir()] stored it, or computed from the rasters for a network
#' made by ihydro 0.2.2 and earlier, which did not.
#' @noRd
.network_fingerprint <- function(input, temp_dir = tempdir()) {
  if ("flowdir_settings" %in% ihydro_layers(input)$layer_name) {
    settings <- read_ihydro(input, "flowdir_settings")
    stored <- settings$value[settings$setting == "network_fingerprint"]
    if (length(stored) == 1L) {
      return(stored)
    }
  }
  .flow_fingerprint(
    d8 = read_ihydro(input, "dem_d8"),
    streams = read_ihydro(input, "dem_streams_d8_sub"),
    temp_dir = temp_dir
  )
}

#' A short ID for the contents of a file
#'
#' Letters only, so no reader takes the ID for a number.
#' @param d Number of letters.
#' @noRd
.file_id <- function(fp, d = 12L) {
  hex <- substr(rlang::hash_file(fp), 1L, d)
  chartr("0123456789abcdef", "abcdefghijklmnop", hex)
}
