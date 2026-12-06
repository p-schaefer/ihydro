#' Derive flow direction, flow accumulation and streams from a DEM
#'
#' Conditions a DEM (optional stream burning and depression correction),
#' derives D8 flow direction and flow accumulation from it, extracts the
#' streams, and writes the rasters to a new GeoPackage. This is the first step
#' of the hydrology workflow; [process_hydrology()] runs it together with
#' [generate_vectors()] and [trace_flowpaths()].
#'
#' @details
#' The steps, in order: stream burning (with `burn_streams`), depression
#' correction (`depression_corr`), D8 flow direction and flow accumulation,
#' stream extraction (`threshold`, `min_length`), and trimming of the streams
#' to the mapped ones (with `stream_keep_thresh`).
#'
#' @section Stream burning:
#' With `burn_streams`, the DEM is lowered along the mapped streams before the
#' flow directions are derived, in one or both of two ways. At least one of
#' `burn_depth` and `burn_slope_depth` is needed.
#' - **Sloped burn** (`burn_slope_depth`, `burn_slope_dist`): cells within
#'   `burn_slope_dist` of a mapped stream are lowered by `burn_slope_depth` at
#'   the stream, decreasing linearly to 0 at `burn_slope_dist`. This directs
#'   surface flow to the nearest mapped stream.
#' - **Burn along the lines** (`burn_depth`): the cells along the mapped
#'   streams are lowered by `burn_depth`, and the cells just beside them by
#'   one or two thirds of it, so the burned channel has sloping sides.
#'
#' The burned DEM is then smoothed with
#' [whitebox::wbt_feature_preserving_smoothing()].
#'
#' @section Trimming to mapped streams:
#' With `stream_keep_thresh`, `dem_streams_d8_sub` keeps only the DEM-derived
#' streams that follow `burn_streams`. Each stream link of `dem_streams_d8` is
#' cut into pieces of equal length, as close to `chunk_size` meters as the
#' length of the link allows (a link shorter than 1.5 times `chunk_size` is
#' one piece). A piece's overlap is the share of its `stream_keep_dembuff`
#' buffer that lies inside the `stream_keep_burnbuff` buffer of
#' `burn_streams`. Each link is trimmed from
#' its upstream end up to the first piece whose overlap exceeds
#' `stream_keep_thresh`; that piece and everything downstream of it on the
#' link are kept. Links without such a piece are dropped. Only use this when
#' `burn_streams` is accurate, and burned deeply enough that the extracted
#' streams line up with it.
#'
#' Trimming changes only which cells count as streams. Flow direction, flow
#' accumulation and the catchments derived from them are those of the DEM, as
#' without trimming:
#' - Where a whole tributary is trimmed away, the stream it joined has no
#'   confluence there any more. The links above and below the former
#'   confluence become one link, and its subbasin includes the area of the
#'   trimmed tributary.
#' - Where a stretch is trimmed away *below* a kept one (mapped streams
#'   interrupted by infiltration or buried in urban areas, or mapped a little
#'   off the DEM valley), the water of the kept stretch still follows its D8
#'   flow path. That path, down to the next kept stream or to the edge of the
#'   DEM, is put back into `dem_streams_d8_sub` as a *virtual* stream, so the
#'   network is never cut into separate parts. The virtual cells are recorded
#'   in `dem_streams_d8_virtual`, and [generate_vectors()] flags them in its
#'   outputs.
#'
#' See `vignette("stream-keep")` for a worked example.
#'
#' @param dem The DEM: a file path, or a `SpatRaster` or `PackedSpatRaster`.
#'   It must have a projected CRS.
#' @param threshold Integer. Flow accumulation (number of upstream cells) at
#'   which a stream starts.
#' @param burn_streams Mapped streams to burn into the DEM: a file path, or an
#'   `sf`, `SpatVector` or `PackedSpatVector` of lines. `NULL` (default) for no
#'   burning. See the section on stream burning.
#' @param stream_keep_thresh Numeric in (0, 1\], or `NULL` (default) to keep
#'   all DEM-derived streams. The overlap with `burn_streams` that a piece of a
#'   DEM-derived stream must exceed to be kept. Needs `burn_streams`. See the
#'   section on trimming.
#' @param chunk_size Numeric. Only used with `stream_keep_thresh`: length, in
#'   meters, of the pieces each DEM-derived stream link is cut into before its
#'   overlap with `burn_streams` is measured. Smaller pieces trim links more
#'   precisely; a piece is never shorter than one cell. Default 250.
#' @param stream_keep_burnbuff Numeric. Only used with `stream_keep_thresh`:
#'   half-width, in meters, of the buffer around `burn_streams` that a
#'   DEM-derived stream must fall into to count as overlapping. Larger values
#'   tolerate more positional error in `burn_streams`. Default 25.
#' @param stream_keep_dembuff Numeric. Only used with `stream_keep_thresh`:
#'   half-width, in meters, of the buffer around each DEM-derived stream
#'   piece; its share inside the `burn_streams` buffer is the piece's overlap.
#'   Default 1.
#' @param burn_depth Numeric, or `NULL` (default). Depth of the burn along
#'   `burn_streams`, in the elevation units of the DEM.
#' @param burn_slope_dist Numeric, or `NULL` (default). Distance from
#'   `burn_streams`, in meters, over which the sloped burn is applied.
#' @param burn_slope_depth Numeric, or `NULL` (default). Depth of the sloped
#'   burn at `burn_streams`, in the elevation units of the DEM.
#' @param min_length Numeric, or `NULL` (default) to keep all streams. First
#'   order tributaries shorter than this, in meters, are removed
#'   ([whitebox::wbt_remove_short_streams()]).
#' @param depression_corr Character. How depressions in the DEM are removed
#'   before the flow directions are derived: `"fill"` (default;
#'   [whitebox::wbt_fill_depressions()]), `"breach"`
#'   ([whitebox::wbt_breach_depressions()]), or `"none"` for a DEM that is
#'   already hydrologically conditioned. `NULL` is read as `"none"`.
#' @param output_filename Character. Path of the GeoPackage to write. It must
#'   end in `.gpkg` and not exist yet.
#' @param return_products Logical. If `TRUE`, the rasters are also returned in
#'   the result, as `PackedSpatRaster`s named after their files (`dem_d8.tif`,
#'   ...). Default `FALSE`.
#' @param temp_dir Character, or `NULL` (default) for a new temporary
#'   directory. Directory for intermediate files. It is removed at the end
#'   only if this call created it.
#' @param compress Logical. If `TRUE`, the intermediate rasters written by
#'   WhiteboxTools are compressed. Default `FALSE`.
#' @param verbose Logical. If `TRUE`, progress messages are printed. Default
#'   `FALSE`.
#'
#' @return An `ihydro` object: a list whose element `outfile` is the path of
#'   the GeoPackage (see [as.ihydro()]). The GeoPackage holds the rasters
#' - `dem_raw`: the input DEM;
#' - `dem_final`: the DEM after burning and depression correction;
#' - `dem_d8`: the D8 flow direction (WhiteboxTools pointer);
#' - `dem_accum_d8`: the D8 flow accumulation, in upstream cells;
#' - `dem_accum_d8_sca`: the D8 flow accumulation, as specific contributing
#'   area;
#' - `dem_streams_d8`: the streams extracted with `threshold` (and
#'   `min_length`);
#' - `dem_streams_d8_sub`: the streams the network is built from. Without
#'   `stream_keep_thresh`, the same as `dem_streams_d8`; with it, the streams
#'   kept by the trimming and the virtual streams that connect them;
#' - `dem_streams_d8_virtual`: only with `stream_keep_thresh`: the virtual
#'   stream cells of `dem_streams_d8_sub` (1; `NA` elsewhere);
#'
#'   and the polygon `DEM_Extent`.
#'
#' @seealso [process_hydrology()] for the whole workflow in one call,
#'   [generate_vectors()] for the next step, [read_ihydro()] and
#'   [ihydro_layers()] to access the results, and
#'   [plot()][plot.ihydro] to map them.
#'
#' @examples
#' \dontrun{
#' flowdir <- process_flowdir(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   burn_depth = 5,
#'   depression_corr = "breach",
#'   output_filename = file.path(tempdir(), "flowdir.gpkg")
#' )
#'
#' ihydro_layers(flowdir)
#'
#' # The stream cells over the flow accumulation (log10 of the upstream cells)
#' plot(flowdir, background = "dem_accum_d8")
#'
#' # Keep only the DEM streams that follow the mapped streams
#' trimmed <- process_flowdir(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 100L,
#'   burn_streams = ex_data("streams.shp"),
#'   burn_depth = 5,
#'   depression_corr = "breach",
#'   stream_keep_thresh = 0.5,
#'   output_filename = file.path(tempdir(), "flowdir_trimmed.gpkg")
#' )
#' summary(trimmed) # with the length of the virtual streams
#' }
#'
#' @export
process_flowdir <- function(
  dem,
  threshold,
  burn_streams = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  min_length = NULL,
  depression_corr = c("fill", "breach", "none"),
  output_filename,
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
) {
  threshold <- .check_flowdir_args(
    threshold = threshold,
    burn_streams = burn_streams,
    burn_depth = burn_depth,
    burn_slope_dist = burn_slope_dist,
    burn_slope_depth = burn_slope_depth,
    min_length = min_length
  )
  .check_stream_keep_args(
    stream_keep_thresh,
    burn_streams,
    stream_keep_burnbuff,
    stream_keep_dembuff
  )
  .check_flag(return_products)
  .check_flag(compress)
  .check_flag(verbose)

  output_filename <- normalizePath(output_filename, mustWork = FALSE)
  .check_gpkg_path(output_filename, new = TRUE)

  temp_dir <- .ensure_temp_dir(temp_dir)
  # returned products can still reference files in temp_dir
  on.exit(if (!isTRUE(return_products)) .cleanup_temp_dir(temp_dir), add = TRUE)
  depression_corr <- .match_depression_corr(depression_corr)

  out_dir <- dirname(output_filename)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  if (normalizePath(out_dir) == temp_dir) {
    cli::cli_abort("{.arg output_filename} must not be inside {.arg temp_dir}.")
  }

  # WhiteboxTools reads and writes the rasters below as files in temp_dir
  .local_tool_options(temp_dir, compress = compress)
  gdal_arg <- if (compress) "COMPRESS=NONE" else NULL

  # ── The DEM, as given and as it will be conditioned ─────────────────────
  dem <- .process_input(dem, working_dir = temp_dir)
  if (!inherits(dem, "SpatRaster")) {
    cli::cli_abort("{.arg dem} must resolve to a {.cls SpatRaster}.")
  }
  names(dem) <- "Elevation"
  for (file in c("dem_final.tif", "dem_raw.tif")) {
    terra::writeRaster(
      dem,
      file.path(temp_dir, file),
      overwrite = TRUE,
      gdal = gdal_arg,
      datatype = "FLT4S"
    )
  }

  # ── Condition the DEM: burn the mapped streams, remove depressions ──────
  if (!is.null(burn_streams)) {
    .say(verbose, "Burning Streams into DEM")
    .burn_dem(
      dem,
      burn_streams,
      burn_depth,
      burn_slope_dist,
      burn_slope_depth,
      temp_dir,
      gdal_arg
    )
  }
  if (depression_corr != "none") {
    .say(verbose, "Hydrologically conditioning DEM")
    .correct_depressions(depression_corr)
  }

  # ── Flow direction, flow accumulation and streams ───────────────────────
  .say(verbose, "Generating D8 pointer")
  whitebox::wbt_d8_pointer(dem = "dem_final.tif", output = "dem_d8.tif")

  .say(verbose, "Generating D8 flow accumulation")
  whitebox::wbt_d8_flow_accumulation(
    input = "dem_d8.tif",
    output = "dem_accum_d8.tif",
    out_type = "cells",
    pntr = TRUE
  )
  whitebox::wbt_d8_flow_accumulation(
    input = "dem_d8.tif",
    output = "dem_accum_d8_sca.tif",
    out_type = "sca",
    pntr = TRUE
  )

  .say(verbose, "Extracting streams")
  .extract_streams(threshold, min_length, temp_dir, verbose)

  # ── The streams the network is built from ───────────────────────────────
  raster_files <- c(
    "dem_raw.tif",
    "dem_final.tif",
    "dem_d8.tif",
    "dem_accum_d8.tif",
    "dem_accum_d8_sca.tif",
    "dem_streams_d8.tif",
    "dem_streams_d8_sub.tif"
  )
  if (is.null(stream_keep_thresh)) {
    all_streams <- terra::rast(file.path(temp_dir, "dem_streams_d8.tif"))
    names(all_streams) <- "dem_streams_d8_sub"
    terra::writeRaster(
      all_streams,
      file.path(temp_dir, "dem_streams_d8_sub.tif"),
      overwrite = TRUE
    )
  } else {
    .say(verbose, "Trimming DEM streams to match burn_streams")
    .trim_streams_to_burn(
      dem = dem,
      burn_streams = burn_streams,
      stream_keep_thresh = stream_keep_thresh,
      chunk_size = chunk_size,
      stream_keep_burnbuff = stream_keep_burnbuff,
      stream_keep_dembuff = stream_keep_dembuff,
      temp_dir = temp_dir,
      verbose = verbose
    )
    raster_files <- c(raster_files, "dem_streams_d8_virtual.tif")
  }

  # ── Write the GeoPackage ────────────────────────────────────────────────
  dem_raw <- terra::rast(file.path(temp_dir, "dem_raw.tif"))
  dem_raw |>
    terra::ext() |>
    terra::as.polygons(crs = terra::crs(dem_raw)) |>
    sf::st_as_sf() |>
    sf::write_sf(
      output_filename,
      layer = "DEM_Extent",
      append = TRUE,
      delete_layer = FALSE,
      delete_dsn = FALSE
    )

  .say(verbose, "Writing rasters to GeoPackage")
  # Each raster is stored under its file name (not under the raster's own
  # name: the input DEM is named "Elevation", and is the layer `dem_raw`)
  for (file in raster_files) {
    .write_raster_gpkg(
      terra::rast(file.path(temp_dir, file)),
      output_filename,
      layer_name = sub("\\.tif$", "", file)
    )
  }

  output <- list(outfile = output_filename)
  if (return_products) {
    products <- lapply(
      stats::setNames(raster_files, raster_files),
      function(file) terra::wrap(terra::rast(file.path(temp_dir, file)))
    )
    output <- c(output, products)
  } else {
    .clean_temp_files(temp_dir)
  }

  structure(output, class = "ihydro")
}


# ── Argument checks ───────────────────────────────────────────────────────────

#' Check the arguments that describe how the DEM is processed
#'
#' Shared by [process_flowdir()] and [process_hydrology()], which checks them
#' before it starts so that a mistake is reported at once.
#' @return `threshold`, as an integer.
#' @noRd
.check_flowdir_args <- function(
  threshold,
  burn_streams,
  burn_depth,
  burn_slope_dist,
  burn_slope_depth,
  min_length,
  call = rlang::caller_env()
) {
  if (!is.integer(threshold)) {
    if (as.integer(threshold) != threshold) {
      cli::cli_alert_info("{.arg threshold} was converted to an integer.")
    }
    threshold <- as.integer(threshold)
  }
  if (!is.null(burn_streams)) {
    if (is.null(burn_depth) && is.null(burn_slope_depth)) {
      cli::cli_abort(
        "{.arg burn_depth} and/or {.arg burn_slope_depth} must be provided when {.arg burn_streams} is present",
        call = call
      )
    }
    .check_numeric_or_null(burn_depth, call = call)
    .check_numeric_or_null(burn_slope_dist, call = call)
    .check_numeric_or_null(burn_slope_depth, call = call)
  }
  .check_numeric_or_null(min_length, call = call)
  threshold
}

#' Check the arguments of the trimming to mapped streams
#' @noRd
.check_stream_keep_args <- function(
  stream_keep_thresh,
  burn_streams,
  stream_keep_burnbuff,
  stream_keep_dembuff,
  call = rlang::caller_env()
) {
  if (is.null(stream_keep_thresh)) {
    return(invisible(NULL))
  }
  if (is.null(burn_streams)) {
    cli::cli_abort(
      "{.arg stream_keep_thresh} needs {.arg burn_streams}: the streams to trim the DEM network to.",
      call = call
    )
  }
  is_share <- is.numeric(stream_keep_thresh) &&
    length(stream_keep_thresh) == 1L &&
    !is.na(stream_keep_thresh) &&
    stream_keep_thresh > 0 &&
    stream_keep_thresh <= 1
  if (!is_share) {
    cli::cli_abort(
      "{.arg stream_keep_thresh} must be a single number > 0 and <= 1.",
      call = call
    )
  }
  if (!is.numeric(stream_keep_burnbuff) || !is.numeric(stream_keep_dembuff)) {
    cli::cli_abort(
      "{.arg stream_keep_burnbuff} and {.arg stream_keep_dembuff} must be numeric.",
      call = call
    )
  }
  invisible(NULL)
}

#' Resolve `depression_corr`
#'
#' `NULL` is accepted as `"none"`: it was documented as "no correction"
#' before `"none"` existed (when it silently meant `"fill"`).
#' @noRd
.match_depression_corr <- function(depression_corr) {
  choices <- c("fill", "breach", "none")
  if (is.null(depression_corr)) {
    return("none")
  }
  if (identical(depression_corr, choices)) {
    return(choices[1])
  }
  rlang::arg_match0(depression_corr, choices, arg_nm = "depression_corr")
}


# ── Steps of process_flowdir() ────────────────────────────────────────────────
# Each step reads and writes rasters in the WhiteboxTools working directory
# (temp_dir), under the names they have in the GeoPackage.

#' Burn the mapped streams into `dem_final.tif`
#'
#' Applies whichever of the two burns was asked for: the sloped burn
#' (`burn_slope_depth`), the burn along the lines (`burn_depth`), or both, and
#' then smooths the burned DEM.
#' @noRd
.burn_dem <- function(
  dem,
  burn_streams,
  burn_depth,
  burn_slope_dist,
  burn_slope_depth,
  temp_dir,
  gdal_arg
) {
  burn_slope_dist <- if (is.null(burn_slope_dist)) Inf else burn_slope_dist
  burn_slope_depth <- if (is.null(burn_slope_depth)) 0 else abs(burn_slope_depth)
  burn_depth <- if (is.null(burn_depth)) 0 else abs(burn_depth)

  dem_crs <- terra::crs(dem)
  burn_streams <- .process_input(
    burn_streams,
    align_to = .crs_template(dem_crs, lines = TRUE),
    clip_region = terra::as.polygons(terra::ext(dem), crs = dem_crs),
    working_dir = temp_dir
  )
  burn_streams <- burn_streams[, 1]

  burned <- dem
  if (burn_slope_depth != 0) {
    burned <- burned +
      .sloped_burn(dem, burn_streams, burn_slope_dist, burn_slope_depth, temp_dir)
  }
  if (burn_depth != 0) {
    burned <- .burn_along_lines(
      burned,
      burn_streams,
      burn_depth,
      width = sqrt(terra::res(dem)[[1]])
    )
  }

  terra::writeRaster(
    burned,
    file.path(temp_dir, "dem_final.tif"),
    overwrite = TRUE,
    gdal = gdal_arg,
    datatype = "FLT4S"
  )
  whitebox::wbt_feature_preserving_smoothing(
    dem = "dem_final.tif",
    output = "dem_final.tif"
  )
  invisible(NULL)
}

#' Change in elevation of the sloped burn
#'
#' @return `SpatRaster`: `-burn_slope_depth` on the cells of the mapped
#'   streams, rising linearly to 0 at `burn_slope_dist` from them (the largest
#'   distance of a cell inside that buffer); 0 everywhere else.
#' @noRd
.sloped_burn <- function(dem, burn_streams, burn_slope_dist, burn_slope_depth, temp_dir) {
  on_stream <- terra::mask(dem, burn_streams, updatevalue = NA)
  on_stream[!is.na(on_stream)] <- 1
  on_stream[is.na(on_stream)] <- 0
  terra::writeRaster(
    on_stream,
    file.path(temp_dir, "stream_temp.tif"),
    overwrite = TRUE,
    datatype = "FLT4S"
  )
  whitebox::wbt_euclidean_distance(
    input = file.path(temp_dir, "stream_temp.tif"),
    output = file.path(temp_dir, "stream_ds_dist.tif"),
    verbose_mode = FALSE
  )

  on_stream[on_stream != 1] <- NA
  near_stream <- as.numeric(terra::buffer(on_stream, width = burn_slope_dist))
  near_stream[near_stream == 0] <- NA

  dist <- terra::rast(file.path(temp_dir, "stream_ds_dist.tif")) * near_stream
  max_dist <- unlist(terra::global(dist, "max", na.rm = TRUE), use.names = FALSE)
  if (max_dist == 0) {
    cli::cli_abort("{.arg burn_slope_dist} is too small for the supplied dem.")
  }
  change <- (dist - max_dist) / max_dist
  change[is.na(change)] <- 0
  change * burn_slope_depth
}

#' Lower a DEM along lines
#'
#' The burn is applied in three nested steps of a third of `burn_depth`
#' each: to the cells touched by the lines buffered by 3, 2 and 1 times
#' `width`. Cells along the lines are in all three buffers and are lowered
#' by `burn_depth`; cells beside them by one or two thirds of it, which
#' gives the burned channel sloping sides.
#'
#' @param dem `SpatRaster`.
#' @param lines `SpatVector` of lines, in the CRS of `dem`.
#' @param burn_depth Depth of the burn along the lines, in the units of
#'   `dem`.
#' @param width Width of the innermost buffer, in map units.
#' @return `dem`, lowered.
#' @noRd
.burn_along_lines <- function(dem, lines, burn_depth, width) {
  lines <- sf::st_as_sf(lines)
  for (n_widths in 3:1) {
    beside_lines <- terra::mask(
      dem,
      terra::vect(sf::st_buffer(lines, width * n_widths))
    )
    dem <- terra::ifel(is.na(beside_lines), dem, dem - burn_depth / 3)
  }
  dem
}

#' Remove the depressions of `dem_final.tif`
#' @noRd
.correct_depressions <- function(depression_corr) {
  switch(
    depression_corr,
    fill = whitebox::wbt_fill_depressions(
      dem = "dem_final.tif",
      output = "dem_final.tif"
    ),
    breach = whitebox::wbt_breach_depressions(
      dem = "dem_final.tif",
      output = "dem_final.tif",
      fill_pits = TRUE
    )
  )
  invisible(NULL)
}

#' Extract the streams from the flow accumulation, as `dem_streams_d8.tif`
#' @noRd
.extract_streams <- function(threshold, min_length, temp_dir, verbose) {
  whitebox::wbt_extract_streams(
    flow_accum = "dem_accum_d8.tif",
    output = "dem_streams_d8.tif",
    threshold = threshold
  )
  if (is.null(min_length)) {
    return(invisible(NULL))
  }
  .say(verbose, "Trimming short streams")
  file.rename(
    file.path(temp_dir, "dem_streams_d8.tif"),
    file.path(temp_dir, "dem_streams_d8_totrim.tif")
  )
  whitebox::wbt_remove_short_streams(
    d8_pntr = "dem_d8.tif",
    streams = "dem_streams_d8_totrim.tif",
    output = "dem_streams_d8.tif",
    min_length = min_length
  )
  invisible(NULL)
}

#' Keep the DEM streams that follow the mapped streams
#'
#' Every link of `dem_streams_d8.tif` is cut into pieces of about `chunk_size`
#' meters, each piece is scored by its overlap with the mapped streams, and
#' each link keeps its cells from the first piece that overlaps enough down to
#' its end (see `.keep_stream_pieces()`). The D8 flow path below every kept
#' cell is then added back as virtual stream cells, so that the kept streams
#' form one connected network.
#'
#' Writes `dem_streams_d8_sub.tif` (kept and virtual cells) and
#' `dem_streams_d8_virtual.tif` (virtual cells only).
#' @noRd
.trim_streams_to_burn <- function(
  dem,
  burn_streams,
  stream_keep_thresh,
  chunk_size,
  stream_keep_burnbuff,
  stream_keep_dembuff,
  temp_dir,
  verbose
) {
  temp_file <- function(name) file.path(temp_dir, name)
  whitebox::wbt_stream_link_identifier(
    d8_pntr = "dem_d8.tif",
    streams = "dem_streams_d8.tif",
    output = "dem_streams_d8_link.tif"
  )
  all_streams <- terra::rast(temp_file("dem_streams_d8.tif"))
  d8 <- terra::rast(temp_file("dem_d8.tif"))

  pieces <- .stream_link_pieces(
    links = terra::rast(temp_file("dem_streams_d8_link.tif")),
    d8 = d8,
    accum = terra::rast(temp_file("dem_accum_d8.tif")),
    piece_length = chunk_size
  )

  # Overlap: the share of the narrow buffer of each piece that lies inside
  # the wide buffers of the mapped streams. One buffer per mapped stream; they
  # are not unioned (see .burn_overlap()).
  burn_buffers <- .process_input(
    burn_streams,
    align_to = .crs_template(terra::crs(dem), lines = TRUE)
  ) |>
    sf::st_as_sf() |>
    sf::st_geometry() |>
    sf::st_buffer(
      units::as_units(stream_keep_burnbuff, "m"),
      endCapStyle = "FLAT"
    )
  piece_buffers <- .buffer_pieces(
    sf::st_set_crs(pieces$lines, sf::st_crs(burn_buffers)),
    units::as_units(stream_keep_dembuff, "m")
  )
  keep_piece <- .keep_stream_pieces(
    link = pieces$link,
    piece = pieces$piece,
    overlap = .burn_overlap(piece_buffers, burn_buffers),
    thresh = stream_keep_thresh
  )

  kept <- terra::rast(all_streams, vals = NA_real_)
  kept_cells <- pieces$cells$cell[keep_piece[pieces$cells$piece_index]]
  if (length(kept_cells) > 0L) {
    kept[kept_cells] <- 1
  }

  # The water of a kept stream follows its D8 flow path whether or not the
  # stretch below it was kept. That path is put back as virtual stream cells,
  # so the network stays connected and follows the flow directions of the DEM.
  filled <- .d8_fill_downstream(kept = kept, streams = all_streams, d8 = d8)
  .say(
    verbose,
    "Added {filled$n_added} virtual stream cell{?s} downstream of kept streams"
  )

  trimmed <- filled$rast
  names(trimmed) <- "dem_streams_d8_sub"
  terra::writeRaster(
    trimmed,
    temp_file("dem_streams_d8_sub.tif"),
    overwrite = TRUE
  )

  virtual <- terra::rast(trimmed, vals = NA_real_)
  if (length(filled$added) > 0L) {
    virtual[filled$added] <- 1
  }
  names(virtual) <- "dem_streams_d8_virtual"
  terra::writeRaster(
    virtual,
    temp_file("dem_streams_d8_virtual.tif"),
    overwrite = TRUE
  )
  invisible(NULL)
}

#' Cut every stream link into pieces of about the same length
#'
#' Works on the stream cells. Each cell stands for the D8 step from its centre
#' to the centre of the cell it drains to, so a link's length is the sum of
#' the steps of its cells (as WhiteboxTools measures it). A link of length `L`
#' is cut into `round(L / piece_length)` pieces (at least one, and at most
#' one per cell) of equal length, and each cell goes to the piece that the
#' middle of its step falls in. Pieces are numbered from the upstream end of
#' their link.
#'
#' @param links `SpatRaster`: link ID of every stream cell (`NA` elsewhere).
#' @param d8 `SpatRaster`: whitebox D8 pointer.
#' @param accum `SpatRaster`: D8 flow accumulation. It grows downstream, which
#'   gives the order of a link's cells.
#' @param piece_length Length of the pieces, in map units.
#' @return A list, with one element per piece (ordered by link, then piece)
#'   in `link`, `piece` and `lines` (`sfc`, without a CRS: the line through
#'   the centres of the piece's cells, down to the centre of the cell that
#'   its last cell drains to; a point for a piece of one cell that drains
#'   nowhere), and `cells`: a data frame of the stream cells with `cell` and
#'   `piece_index`, the position of the cell's piece in the other elements.
#' @noRd
.stream_link_pieces <- function(links, d8, accum, piece_length) {
  cell <- .stream_cells(links)
  link <- terra::extract(links, cell)[, 1]
  downstream <- order(link, terra::extract(accum, cell)[, 1])
  cell <- cell[downstream]
  link <- link[downstream]

  pointer <- terra::extract(d8, cell)[, 1]
  drains_to <- .d8_next_cell(cell, pointer, terra::nrow(d8), terra::ncol(d8))
  step <- .d8_step_length(pointer, terra::res(d8))
  step[is.na(drains_to)] <- 0 # off the grid: no step

  link_length <- stats::ave(step, link, FUN = sum)
  middle_of_step <- stats::ave(step, link, FUN = cumsum) - step / 2
  n_cells <- stats::ave(step, link, FUN = length)
  n_pieces <- pmin(n_cells, pmax(1, round(link_length / piece_length)))
  piece <- pmin(n_pieces, floor(middle_of_step / (link_length / n_pieces)) + 1)
  piece[link_length == 0] <- 1 # a single cell that drains nowhere
  # number the pieces 1, 2, ... (a piece no longer than a step can be empty)
  piece <- stats::ave(piece, link, FUN = function(p) match(p, unique(p)))

  # the cells are in order of link and piece, and so are the pieces
  first_cell_of_piece <- !duplicated(cbind(link, piece))
  piece_index <- cumsum(first_cell_of_piece)

  centre <- terra::xyFromCell(links, cell)
  end_of_step <- terra::xyFromCell(links, drains_to)
  lines <- lapply(split(seq_along(cell), piece_index), function(i) {
    last <- i[length(i)]
    xy <- rbind(
      centre[i, , drop = FALSE],
      if (!is.na(drains_to[last])) end_of_step[last, , drop = FALSE]
    )
    if (nrow(xy) > 1L) sf::st_linestring(xy) else sf::st_point(xy[1, ])
  })

  list(
    link = link[first_cell_of_piece],
    piece = piece[first_cell_of_piece],
    lines = sf::st_sfc(unname(lines)),
    cells = data.frame(cell = cell, piece_index = piece_index)
  )
}

#' Buffer the pieces of the stream links
#'
#' Lines get flat ends, so that the buffers of the pieces of a link do not
#' overlap; a piece that is a single point gets a disc.
#' @noRd
.buffer_pieces <- function(pieces, width) {
  is_point <- as.character(sf::st_geometry_type(pieces)) == "POINT"
  buffers <- vector("list", length(pieces))
  buffers[!is_point] <- sf::st_buffer(
    pieces[!is_point],
    width,
    endCapStyle = "FLAT"
  )
  buffers[is_point] <- sf::st_buffer(pieces[is_point], width)
  sf::st_sfc(buffers, crs = sf::st_crs(pieces))
}

#' Which pieces of each stream link the trimming keeps
#'
#' A link is trimmed from its upstream end: the first piece whose overlap
#' exceeds `thresh`, and every piece below it on the link, are kept. A link
#' without such a piece is dropped.
#'
#' @param link Link of each piece.
#' @param piece Position of each piece on its link, counted from the upstream
#'   end.
#' @param overlap Share of each piece inside the burn buffers (`NA`: touches
#'   none, counted as 0).
#' @param thresh `stream_keep_thresh`.
#' @return Logical vector, one value per piece.
#' @noRd
.keep_stream_pieces <- function(link, piece, overlap, thresh) {
  pass <- !is.na(overlap) & overlap > thresh
  first <- tapply(ifelse(pass, piece, Inf), link, min)
  piece >= as.vector(first)[match(as.character(link), names(first))]
}

#' Share of each polygon that lies inside the union of other polygons
#'
#' For each `x[i]`, returns `area(x[i] ∩ union(y)) / area(x[i])`, or `NA` when
#' `x[i]` touches no `y`. The union of all `y` is never formed. The `x` are
#' taken in groups of neighbours (`x` is expected in an order that keeps
#' neighbours together, as the pieces of stream links are); for each group,
#' only the `y` that its members touch (found with a spatial index) are
#' unioned, and the group is intersected with that union in one call. The
#' cost grows with the number of `x`, not with the number of `x` times the
#' number of `y`, and the groups are shared out over the current future plan.
#'
#' @param x,y `sfc` polygons in the same projected CRS.
#' @param n_workers Number of workers (default: those of the current plan).
#' @param group_size Number of `x` in a group.
#' @return Numeric vector, one value per element of `x`.
#' @noRd
.burn_overlap <- function(x, y, n_workers = .n_workers(), group_size = 50L) {
  share <- rep(NA_real_, length(x))
  touched <- sf::st_intersects(x, y)
  touching <- which(lengths(touched) > 0L)
  if (length(touching) == 0L) {
    return(share)
  }

  groups <- split(touching, ceiling(seq_along(touching) / group_size))
  tasks <- lapply(groups, function(i) {
    list(x = x[i], y = y[unique(unlist(touched[i], use.names = FALSE))])
  })

  share_inside <- carrier::crate(function(task) {
    inside <- sf::st_intersection(task$x, sf::st_union(task$y))
    # `idx`: which of `task$x` each intersection belongs to (an `x` that only
    # touches the union has none, and a share of 0)
    of_x <- attr(inside, "idx")[, 1]
    share <- numeric(length(task$x))
    share[of_x] <- as.numeric(sf::st_area(inside)) /
      as.numeric(sf::st_area(task$x[of_x]))
    share
  })

  shares <- if (n_workers > 1L && length(tasks) > 1L) {
    furrr::future_map(
      tasks,
      share_inside,
      .options = furrr::furrr_options(
        globals = FALSE,
        # sf must be loaded before the worker subsets an sfc: without it,
        # `[` drops the sfc class on a fresh worker ("bad value")
        packages = "sf",
        seed = NULL
      )
    )
  } else {
    lapply(tasks, share_inside)
  }

  share[unlist(groups, use.names = FALSE)] <- unlist(shares, use.names = FALSE)
  share
}
