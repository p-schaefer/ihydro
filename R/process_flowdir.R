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
#' and the streams, which start either where the flow accumulation reaches
#' `threshold` or at given stream heads (`stream_heads`). The streams from
#' `threshold` can be trimmed to the mapped ones (`stream_keep_thresh`).
#'
#' The settings that were used, including those that were estimated, are stored
#' in the table `flowdir_settings`. Of a `burn_streams` file it has the name
#' only, not the folder. Its row `network_fingerprint` identifies the flow
#' directions and the streams: with it, [fasttrib_points()] can tell the weights
#' of this network from those of another.
#'
#' [check_streams()] reports the problems of a mapped stream layer before it
#' is used here, and [assess_streams()] measures how well the derived streams
#' follow it.
#'
#' @section Cells without elevation:
#' The NoData cells of `dem` stay without a value in every layer, and are an
#' edge of the DEM: flow that reaches them ends there. Around a DEM cut to a
#' study area that is what is wanted. A NoData region inside the DEM (a lake
#' without elevation, a gap in the data) is an edge all the same: a channel
#' beside it can drain into it, against the way it was mapped, and the
#' streams above it are not connected to the streams below it.
#' `process_flowdir()` warns of such regions (a warning of class
#' `ihydro_enclosed_nodata`, with the largest regions and where they are),
#' and records their number and their cells in `flowdir_settings`
#' (`nodata_enclosed_regions`, `nodata_enclosed_cells`). It does not change
#' them: to let the flow cross a region, give its cells an elevation before
#' the DEM is used here. A region is enclosed when none of its cells, joined
#' to their neighbours in all eight directions, is on the edge of the raster.
#'
#' @section Stream burning:
#' With `burn_streams`, the DEM is lowered along the mapped streams before the
#' flow directions are derived. The three methods only use where the lines
#' are, so they do not depend on the direction the lines were digitized in,
#' and tolerate small gaps and braided channels.
#' - **Carving** (`burn_method = "carve"`): only the cells on the mapped
#'   streams are lowered, each as far as it needs to be and no further: to
#'   just below the ground next to it and the stream cells upstream of it.
#'   The DEM then falls all the way along the mapped streams, and no cell on
#'   them has lower ground beside it for the flow to leave to. A cell that
#'   already is the lowest ground, below the stream above it, is not changed;
#'   the embankment of a road the stream passes under is cut by its height;
#'   a stream mapped up the bank is cut down to the channel beside it. There
#'   is no depth or distance to set. Which way is downstream is found from
#'   the DEM: for every cell on the mapped streams, it is the way along them,
#'   to the edge of the DEM or to the lowest cell of its connected part of
#'   them, that climbs least. `flowdir_settings` records the share of the
#'   stream cells that were cut (`burn_carved_share`) and their mean and
#'   largest lowering (`burn_carved_mean`, `burn_carved_max`).
#' - **Sloped burn** (`burn_method = "slope"`): the ground within
#'   `burn_slope_dist` of a mapped stream is first lowered by
#'   `burn_slope_depth` on the stream, less with distance from it, and not at
#'   all at `burn_slope_dist`: by
#'   `burn_slope_depth * (1 - distance / burn_slope_dist)^burn_slope_shape`.
#'   The mapped streams are then carved as above. The slope leads the surface
#'   flow beside a mapped stream to it; it changes more of the DEM than
#'   carving alone. Left out, the width and the depth are set from the DEM:
#'   - `burn_slope_dist` is three cells: the narrowest slope that reaches
#'     beyond the cells beside the stream;
#'   - `burn_slope_depth` is estimated from the terrain across the mapped
#'     streams. For every cell on a mapped stream, the rise is how far it
#'     lies above the lowest ground beside it, within `burn_slope_dist`; it
#'     is 0 where the mapped stream already runs along the lowest ground. The
#'     depth is the one that leaves the stream lower than the cells next to
#'     it by the 90th percentile of the rises.
#' - **Trench burn** (`burn_method = "trench"`): the cells along the mapped
#'   streams are lowered by `burn_depth`, and the cells just beside them by
#'   one or two thirds of it. With `burn_slope_depth`, the ground within
#'   `burn_slope_dist` is first lowered by `burn_slope_depth` at the stream,
#'   decreasing linearly to 0 at `burn_slope_dist`. At least one of
#'   `burn_depth` and `burn_slope_depth` is needed. The burned DEM is then
#'   smoothed with [whitebox::wbt_feature_preserving_smoothing()]. The trench
#'   holds the flow where it is deeper than the relief around the mapped
#'   streams.
#'
#' Without `burn_method`, the method is the one whose settings are given: the
#' trench burn with `burn_depth`, the sloped burn with `burn_slope_dist` or
#' `burn_slope_depth` (and no `burn_depth`), and carving otherwise.
#' `burn_method = "none"` leaves the DEM as it is, and uses `burn_streams`
#' only for the stream heads and the virtual streams (see below).
#'
#' @section Where the streams start:
#' By default a stream starts where the flow accumulation reaches `threshold`,
#' wherever that is.
#'
#' With `stream_heads`, the streams are instead the D8 flow paths from given
#' stream heads down to the edge of the DEM. `stream_heads = "burn_streams"`
#' uses the upstream ends of the mapped streams, so that the network has the
#' extent of the mapped one; a layer of points gives the heads directly.
#' `threshold` is not used. The ends of `burn_streams` are found without
#' regard to the direction the lines were digitized in: every end that
#' neither meets another line nor lies within one cell of one is a stream
#' head (see [check_streams()], which lists them as free ends). An end that
#' nearly touches another line, as at a gap in the mapping, is not.
#'
#' The traced streams follow the flow directions of the DEM, which need not
#' follow the mapped streams everywhere. With `burn_streams`, the stream
#' cells farther than `virtual_dist` from every mapped stream are *virtual*
#' streams: where the flow path leaves the mapped stream, crosses a gap in the
#' mapping, or runs on below its end. They are part of the network like any
#' other stream, are recorded in `dem_streams_d8_virtual`, and are flagged by
#' [generate_vectors()] in its outputs.
#'
#' @section Trimming to mapped streams:
#' With `stream_keep_thresh`, the streams extracted with `threshold` are
#' trimmed to those that follow `burn_streams`, and `dem_streams_d8_sub` holds
#' what is kept. It works with every `burn_method`, but not with
#' `stream_heads`, whose streams already have the extent of the mapped ones.
#'
#' Each stream link of `dem_streams_d8` is cut into pieces of equal length, as
#' close to `chunk_size` meters as the length of the link allows (a link
#' shorter than 1.5 times `chunk_size` is one piece). A piece's overlap is the
#' share of its `stream_keep_dembuff` buffer that lies inside the
#' `stream_keep_burnbuff` buffer of `burn_streams`. Each link is trimmed from
#' its upstream end up to the first piece whose overlap exceeds
#' `stream_keep_thresh`; that piece and everything downstream of it on the
#' link are kept. Links without such a piece are dropped. Only use this when
#' `burn_streams` is accurate, and burned so that the extracted streams line
#' up with it.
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
#'   which a stream starts. Not needed with `stream_heads`.
#' @param burn_streams Mapped streams to burn into the DEM: a file path, or an
#'   `sf`, `SpatVector` or `PackedSpatVector` of lines. `NULL` (default) for no
#'   burning. See the section on stream burning.
#' @param burn_method Character, or `NULL` (default). How `burn_streams` is
#'   burned: `"carve"`, `"slope"`, `"trench"`, or `"none"`. `NULL` is
#'   `"trench"` when `burn_depth` is given, `"slope"` when `burn_slope_dist`
#'   or `burn_slope_depth` is, and `"carve"` otherwise.
#' @param burn_depth Numeric, or `NULL` (default). Only for the trench burn:
#'   depth of the burn along `burn_streams`, in the elevation units of the
#'   DEM.
#' @param burn_slope_dist Numeric, or `NULL` (default). For the sloped and the
#'   trench burn: distance from `burn_streams`, in meters, over which the
#'   slope is applied. `NULL` is three cells for the sloped burn.
#' @param burn_slope_depth Numeric, or `NULL` (default). For the sloped and
#'   the trench burn: depth of the slope at `burn_streams`, in the elevation
#'   units of the DEM. `NULL` estimates it for the sloped burn.
#' @param burn_slope_shape Numeric > 0. Only for the sloped burn: how the burn
#'   falls off with distance. 1 is a straight slope; above 1, the slope is
#'   steeper at the stream and levels off towards `burn_slope_dist`. Default
#'   2.
#' @param stream_heads Where the streams start. `NULL` (default): where the
#'   flow accumulation reaches `threshold`. `"burn_streams"`: at the upstream
#'   ends of `burn_streams`. Or the stream heads themselves: a file path, or an
#'   `sf`, `SpatVector` or `PackedSpatVector` of points. See the section on
#'   where the streams start.
#' @param virtual_dist Numeric, or `NULL` (default) for two cells. Only with
#'   `stream_heads` and `burn_streams`: distance from the mapped streams, in
#'   meters, beyond which a traced stream cell is a virtual stream.
#' @param stream_keep_thresh Numeric in (0, 1\], or `NULL` (default) to keep
#'   all DEM-derived streams. The overlap with `burn_streams` that a piece of a
#'   DEM-derived stream must exceed to be kept. Needs `burn_streams`, and
#'   cannot be used with `stream_heads`. See the section on trimming.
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
#' @param min_length Numeric, or `NULL` (default) to keep all streams. First
#'   order tributaries shorter than this, in meters, are removed
#'   ([whitebox::wbt_remove_short_streams()]).
#' @param depression_corr Character. How depressions in the DEM are removed
#'   before the flow directions are derived: `"fill"`
#'   ([whitebox::wbt_fill_depressions()]), `"breach"`
#'   ([whitebox::wbt_breach_depressions()]), `"breach_least_cost"`
#'   ([whitebox::wbt_breach_depressions_least_cost()], which breaches along
#'   the path that lowers the DEM least, and fills the depressions it cannot
#'   breach within `breach_dist`), or `"none"` for a DEM that is already
#'   hydrologically conditioned. Left out, it is `"breach"` after carving or
#'   a sloped burn, which change the DEM least that way, and `"fill"`
#'   otherwise. `NULL` is read as
#'   `"none"`.
#' @param breach_dist Numeric, or `NULL` (default) for 100. Only for
#'   `depression_corr = "breach_least_cost"`: the distance, in cells, within
#'   which a breach path is searched for.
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
#' - `dem_streams_d8`: the streams extracted with `threshold`, or traced from
#'   `stream_heads` (less those shorter than `min_length`);
#' - `dem_streams_d8_sub`: the streams the network is built from. Without
#'   `stream_keep_thresh`, the same as `dem_streams_d8`; with it, the streams
#'   kept by the trimming and the virtual streams that connect them;
#' - `dem_streams_d8_virtual`: only with `stream_keep_thresh`, or for streams
#'   traced from `stream_heads` with `burn_streams`: the virtual stream cells
#'   of `dem_streams_d8_sub` (1; `NA` elsewhere);
#'
#'   the polygon `DEM_Extent`, and the tables `flowdir_settings` (`setting`,
#'   `value`) and `ihydro_versions` (see [ihydro_layers()]).
#'
#' @seealso [process_hydrology()] for the whole workflow in one call,
#'   [generate_vectors()] for the next step, [check_streams()] and
#'   [assess_streams()] for the mapped streams, [read_ihydro()] and
#'   [ihydro_layers()] to access the results, and
#'   [plot()][plot.ihydro] to map them.
#'
#' @examples
#' \dontrun{
#' flowdir <- process_flowdir(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   output_filename = tempfile(fileext = ".gpkg")
#' )
#'
#' ihydro_layers(flowdir)
#' read_ihydro(flowdir, "flowdir_settings") # with what the burn carved
#'
#' # The stream cells over the flow accumulation (log10 of the upstream cells)
#' plot(flowdir, background = "dem_accum_d8")
#'
#' # Streams that start where the mapped streams do
#' traced <- process_flowdir(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   burn_streams = ex_data("streams.shp"),
#'   stream_heads = "burn_streams",
#'   output_filename = tempfile(fileext = ".gpkg")
#' )
#' assess_streams(traced, ex_data("streams.shp"))
#'
#' # Keep only the streams from `threshold` that follow the mapped streams
#' trimmed <- process_flowdir(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 100L,
#'   burn_streams = ex_data("streams.shp"),
#'   stream_keep_thresh = 0.5,
#'   output_filename = tempfile(fileext = ".gpkg")
#' )
#' summary(trimmed) # with the length of the virtual streams
#' }
#'
#' @export
process_flowdir <- function(
  dem,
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
  output_filename,
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
) {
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
  burn_method <- .match_burn_method(burn_method, burn_depth, burn_slope_dist, burn_slope_depth)
  .check_stream_keep_args(
    stream_keep_thresh,
    burn_streams,
    stream_keep_burnbuff,
    stream_keep_dembuff,
    stream_heads = stream_heads
  )
  .check_flag(return_products)
  .check_flag(compress)
  .check_flag(verbose)

  output_filename <- normalizePath(output_filename, mustWork = FALSE)
  .check_gpkg_path(output_filename, new = TRUE)

  temp_dir <- .ensure_temp_dir(temp_dir)
  # returned products can still reference files in temp_dir
  on.exit(if (!isTRUE(return_products)) .cleanup_temp_dir(temp_dir), add = TRUE)
  depression_corr <- .match_depression_corr(
    depression_corr,
    burned = !is.null(burn_streams) && burn_method %in% c("carve", "slope")
  )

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
  # NoData inside the DEM is an outlet to every step below: said now, and
  # left to the user
  enclosed <- .enclosed_nodata(dem)
  .warn_enclosed_nodata(enclosed, terra::res(dem))
  for (file in c("dem_final.tif", "dem_raw.tif")) {
    .write_wbt_raster(
      dem,
      file.path(temp_dir, file),
      gdal = gdal_arg
    )
  }

  # ── Condition the DEM: burn the mapped streams, remove depressions ──────
  settings <- list(
    burn_streams = .input_name(burn_streams),
    burn_method = if (is.null(burn_streams)) "none" else burn_method,
    depression_corr = depression_corr,
    nodata_enclosed_regions = if (nrow(enclosed) > 0L) nrow(enclosed),
    nodata_enclosed_cells = if (nrow(enclosed) > 0L) sum(enclosed$cells)
  )
  mapped <- NULL
  # the trench burn reads the mapped streams itself
  if (!is.null(burn_streams) && (burn_method != "trench" || !is.null(stream_heads))) {
    mapped <- .read_stream_lines(burn_streams, grid = dem, temp_dir = temp_dir, arg = "burn_streams")
  }
  if (!is.null(burn_streams) && burn_method != "none") {
    .say(verbose, "Burning Streams into DEM")
    burned <- .burn_dem(
      dem = dem,
      burn_streams = burn_streams,
      mapped = mapped,
      burn_method = burn_method,
      burn_depth = burn_depth,
      burn_slope_dist = burn_slope_dist,
      burn_slope_depth = burn_slope_depth,
      burn_slope_shape = burn_slope_shape,
      temp_dir = temp_dir,
      gdal_arg = gdal_arg,
      verbose = verbose
    )
    settings <- c(settings, burned)
  }
  if (depression_corr != "none") {
    .say(verbose, "Hydrologically conditioning DEM")
    settings$breach_dist <- .correct_depressions(depression_corr, breach_dist, temp_dir, gdal_arg)
  }
  # every later layer is derived from dem_final.tif
  .check_dem_nodata(temp_dir)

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

  if (is.null(stream_heads)) {
    .say(verbose, "Extracting streams")
    .extract_streams(threshold, temp_dir)
    settings$threshold <- threshold
  } else {
    .say(verbose, "Tracing streams from their heads")
    settings$stream_heads <- .trace_streams(
      heads = .stream_head_points(stream_heads, mapped, dem, temp_dir, verbose),
      dem = dem,
      temp_dir = temp_dir,
      verbose = verbose
    )
  }
  .remove_short_streams(min_length, temp_dir, verbose)
  settings$min_length <- min_length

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
  if (!is.null(stream_keep_thresh)) {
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
    settings <- c(
      settings,
      list(
        stream_keep_thresh = stream_keep_thresh,
        chunk_size = chunk_size,
        stream_keep_burnbuff = stream_keep_burnbuff,
        stream_keep_dembuff = stream_keep_dembuff
      )
    )
    raster_files <- c(raster_files, "dem_streams_d8_virtual.tif")
  } else {
    all_streams <- terra::rast(file.path(temp_dir, "dem_streams_d8.tif"))
    names(all_streams) <- "dem_streams_d8_sub"
    .write_wbt_raster(
      all_streams,
      file.path(temp_dir, "dem_streams_d8_sub.tif")
    )
    if (!is.null(stream_heads) && !is.null(mapped)) {
      # traced streams away from every mapped stream are virtual streams
      settings$virtual_dist <- .flag_unmapped_streams(mapped, virtual_dist, temp_dir, verbose)
      raster_files <- c(raster_files, "dem_streams_d8_virtual.tif")
    }
  }

  # stored, so that weights can be matched with the network they were made from
  settings$network_fingerprint <- .flow_fingerprint(
    d8 = terra::rast(file.path(temp_dir, "dem_d8.tif")),
    streams = terra::rast(file.path(temp_dir, "dem_streams_d8_sub.tif")),
    temp_dir = temp_dir
  )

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

  .write_table(output_filename, .settings_table(settings), "flowdir_settings")
  .record_versions(output_filename, "process_flowdir", whitebox = TRUE)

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
#' @return `threshold`, as an integer (`NULL` when the streams are traced from
#'   their heads).
#' @noRd
.check_flowdir_args <- function(
  threshold,
  burn_streams,
  burn_method,
  burn_depth,
  burn_slope_dist,
  burn_slope_depth,
  burn_slope_shape,
  stream_heads,
  virtual_dist,
  min_length,
  breach_dist,
  call = rlang::caller_env()
) {
  if (is.null(stream_heads)) {
    if (is.null(threshold)) {
      cli::cli_abort(
        "{.arg threshold} is needed unless {.arg stream_heads} is given.",
        call = call
      )
    }
    if (!is.integer(threshold)) {
      if (as.integer(threshold) != threshold) {
        cli::cli_alert_info("{.arg threshold} was converted to an integer.")
      }
      threshold <- as.integer(threshold)
    }
  } else {
    if (identical(stream_heads, "burn_streams") && is.null(burn_streams)) {
      cli::cli_abort(
        "{.code stream_heads = \"burn_streams\"} needs {.arg burn_streams}: the streams whose heads are traced.",
        call = call
      )
    }
    threshold <- NULL
  }
  if (!is.null(burn_streams)) {
    burn_method <- .match_burn_method(burn_method, burn_depth, burn_slope_dist, burn_slope_depth, call = call)
    if (burn_method == "carve" && !(is.null(burn_depth) && is.null(burn_slope_dist) && is.null(burn_slope_depth))) {
      cli::cli_abort(
        c(
          "{.code burn_method = \"carve\"} has no depth or distance to set.",
          "i" = "{.arg burn_slope_dist} and {.arg burn_slope_depth} belong to {.code burn_method = \"slope\"}, and {.arg burn_depth} to {.code \"trench\"}."
        ),
        call = call
      )
    }
    if (burn_method == "trench" && is.null(burn_depth) && is.null(burn_slope_depth)) {
      cli::cli_abort(
        "{.arg burn_depth} and/or {.arg burn_slope_depth} must be provided with {.code burn_method = \"trench\"}.",
        call = call
      )
    }
    if (burn_method == "slope" && !is.null(burn_depth)) {
      cli::cli_abort(
        c(
          "{.arg burn_depth} is the depth of the trench burn, and is not used with {.code burn_method = \"slope\"}.",
          "i" = "Give the depth of the sloped burn as {.arg burn_slope_depth}, or leave it out to have it estimated."
        ),
        call = call
      )
    }
    .check_numeric_or_null(burn_depth, call = call)
    .check_numeric_or_null(burn_slope_dist, call = call)
    .check_numeric_or_null(burn_slope_depth, call = call)
    if (!is.numeric(burn_slope_shape) || length(burn_slope_shape) != 1L || is.na(burn_slope_shape) || burn_slope_shape <= 0) {
      cli::cli_abort("{.arg burn_slope_shape} must be a single number > 0.", call = call)
    }
  }
  .check_numeric_or_null(virtual_dist, call = call)
  .check_numeric_or_null(min_length, call = call)
  .check_numeric_or_null(breach_dist, call = call)
  threshold
}

#' Resolve `burn_method`
#'
#' `NULL` is the method whose settings are given: the trench burn with
#' `burn_depth` (its depth), so that calls written before `burn_method`
#' existed burn as they did; the sloped burn with `burn_slope_dist` or
#' `burn_slope_depth`; and carving, which has no settings, otherwise.
#' `"none"` leaves the DEM as it is: the mapped streams are then only used
#' for the stream heads and the virtual streams.
#' @noRd
.match_burn_method <- function(
  burn_method,
  burn_depth,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  call = rlang::caller_env()
) {
  if (is.null(burn_method)) {
    if (!is.null(burn_depth)) {
      return("trench")
    }
    if (!is.null(burn_slope_dist) || !is.null(burn_slope_depth)) {
      return("slope")
    }
    return("carve")
  }
  rlang::arg_match0(
    burn_method,
    c("carve", "slope", "trench", "none"),
    arg_nm = "burn_method",
    error_call = call
  )
}

#' Check the arguments of the trimming to mapped streams
#' @noRd
.check_stream_keep_args <- function(
  stream_keep_thresh,
  burn_streams,
  stream_keep_burnbuff,
  stream_keep_dembuff,
  stream_heads = NULL,
  call = rlang::caller_env()
) {
  if (is.null(stream_keep_thresh)) {
    return(invisible(NULL))
  }
  if (!is.null(stream_heads)) {
    cli::cli_abort(
      "{.arg stream_keep_thresh} cannot be used with {.arg stream_heads}: traced streams are not trimmed.",
      call = call
    )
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
#' before `"none"` existed (when it silently meant `"fill"`). Left at its
#' default, it is `"breach"` after carving or a sloped burn (`burned`), which
#' change the DEM least that way, and `"fill"` otherwise.
#' @noRd
.match_depression_corr <- function(depression_corr, burned = FALSE) {
  choices <- c("fill", "breach", "breach_least_cost", "none")
  if (is.null(depression_corr)) {
    return("none")
  }
  if (identical(depression_corr, choices)) {
    return(if (burned) "breach" else "fill")
  }
  rlang::arg_match0(depression_corr, choices, arg_nm = "depression_corr")
}


# ── Steps of process_flowdir() ────────────────────────────────────────────────
# Each step reads and writes rasters in the WhiteboxTools working directory
# (temp_dir), under the names they have in the GeoPackage.

#' Burn the mapped streams into `dem_final.tif`
#'
#' @param burn_streams The mapped streams as given (the trench burn reads them
#'   itself); `mapped`: the same as single `sf` lines.
#' @return A list of the burn settings that were used, including those that
#'   were estimated.
#' @noRd
.burn_dem <- function(
  dem,
  burn_streams,
  mapped,
  burn_method,
  burn_depth,
  burn_slope_dist,
  burn_slope_depth,
  burn_slope_shape,
  temp_dir,
  gdal_arg,
  verbose
) {
  if (burn_method == "trench") {
    .burn_trench(
      dem,
      burn_streams,
      burn_depth,
      burn_slope_dist,
      burn_slope_depth,
      temp_dir,
      gdal_arg
    )
    return(list(
      burn_depth = burn_depth,
      burn_slope_dist = burn_slope_dist,
      burn_slope_depth = burn_slope_depth
    ))
  }

  burned <- dem
  slope <- NULL
  if (burn_method == "slope") {
    distance <- .distance_to_streams(dem, mapped, temp_dir)
    if (is.null(burn_slope_dist)) {
      # three cells: the narrowest slope that spans more than the cells beside
      # the stream
      burn_slope_dist <- 3 * max(terra::res(dem))
    }
    if (is.null(burn_slope_depth)) {
      burn_slope_depth <- as.numeric(
        .estimate_burn_depth(dem, distance, burn_slope_dist, burn_slope_shape, temp_dir)
      )
      if (!is.finite(burn_slope_depth)) {
        cli::cli_abort(c(
          "The depth of the sloped burn could not be estimated.",
          "i" = "Give it as {.arg burn_slope_depth}."
        ))
      }
    }
    .say(
      verbose,
      "Sloped burn: {signif(burn_slope_depth, 3)} deep at the streams, to 0 at {signif(burn_slope_dist, 3)} from them"
    )
    burned <- dem - .slope_burn(distance, burn_slope_dist, abs(burn_slope_depth), burn_slope_shape)
    slope <- list(
      burn_slope_dist = burn_slope_dist,
      burn_slope_depth = burn_slope_depth,
      burn_slope_shape = burn_slope_shape
    )
  }
  carved <- .carve_streams(burned, mapped)
  .say(
    verbose,
    "Carved {signif(100 * carved$share, 2)}% of the cells on the mapped streams, by {signif(carved$mean, 3)} on average and {signif(carved$max, 3)} at most"
  )
  .write_wbt_raster(burned - carved$lowering, file.path(temp_dir, "dem_final.tif"), gdal = gdal_arg)
  c(
    slope,
    list(
      burn_carved_share = carved$share,
      burn_carved_mean = carved$mean,
      burn_carved_max = carved$max
    )
  )
}

#' Carve the uphill steps along the mapped streams
#'
#' A stream runs downhill along the lowest ground, but the DEM along a mapped
#' stream need not: it rises over the embankment of a road the stream passes
#' under, and the line may be drawn up the bank or beside the channel of the
#' DEM. The flow leaves the mapped stream there unless a burn is deeper than
#' the step is high. Here every cell on a mapped stream is instead lowered,
#' only where needed and only as far as needed, to just below the ground next
#' to it and the stream cells upstream of it. The DEM then falls all the way
#' along the mapped streams, and no cell on them has lower ground beside it
#' for the flow to leave to.
#'
#' Up and down the streams is found from the DEM, not from the lines. The
#' cells on the mapped streams are joined to their neighbours on them. The
#' way down from a cell is the path over these cells to the edge of the DEM
#' whose highest cell is lowest, which is its path in the minimum spanning
#' tree of the cells (an edge weighs the higher of its two cells) rooted at
#' the edge of the DEM or at the lowest cell of its connected part of the
#' streams (the way out of a part that ends at a gap in the mapping).
#'
#' @param mapped `sf` lines in the CRS of `dem`.
#' @return `list(lowering, share, mean, max)`: a `SpatRaster` of how far each
#'   cell is lowered (0 off the streams), the share of the stream cells
#'   lowered by more than a hundred times the fall that is added from cell to
#'   cell (the cells at a step), and the mean and the largest lowering of
#'   those cells.
#' @noRd
.carve_streams <- function(dem, mapped) {
  cell <- unique(terra::cells(dem, terra::vect(sf::st_geometry(mapped)), touches = TRUE)[, "cell"])
  z <- terra::extract(dem, cell)[, 1]
  cell <- cell[!is.na(z)]
  z <- z[!is.na(z)]
  n <- length(cell)

  # neighbouring stream cells, and the stream cells at the edge of the DEM
  pairs <- terra::adjacent(dem, cell, directions = 8, pairs = TRUE)
  from <- match(pairs[, 1], cell)
  to <- match(pairs[, 2], cell)
  off_stream <- unique(pairs[is.na(to), 2])
  z_off <- terra::extract(dem, off_stream)[, 1]
  beside_nodata <- off_stream[is.na(z_off)]
  at_edge <- tabulate(from, n) < 8L | seq_len(n) %in% from[pairs[, 2] %in% beside_nodata]
  # the lowest ground next to every stream cell
  z_beside <- z_off[match(pairs[is.na(to), 2], off_stream)]
  beside <- from[is.na(to)][!is.na(z_beside)]
  lowest_beside <- rep(Inf, n)
  lowest_beside[sort(unique(beside))] <- tapply(z_beside[!is.na(z_beside)], beside, min)
  joined <- !is.na(to) & from < to
  from <- from[joined]
  to <- to[joined]

  # The streams can leave over the edge of the DEM, and every connected part
  # of them at its lowest cell: a part that does not reach the edge, as above
  # a gap in the mapping, has no other way out, and one that reaches it only
  # with its headwaters must not be led out there.
  part <- igraph::components(igraph::make_graph(rbind(from, to), n = n, directed = FALSE))$membership
  lowest <- vapply(split(seq_len(n), part), function(i) i[which.min(z[i])], integer(1))
  outlet <- union(which(at_edge), unname(lowest))

  root <- n + 1L
  graph <- igraph::make_graph(
    rbind(c(from, outlet), c(to, rep(root, length(outlet)))),
    n = root,
    directed = FALSE
  )
  weight <- c(pmax(z[from], z[to]), rep(min(z) - 1, length(outlet)))
  tree <- igraph::as_edgelist(igraph::mst(graph, weights = weight), names = FALSE)
  down <- .bfs(root, tree[, 1], tree[, 2], roots = root)

  # Every cell is put below the ground next to it and then, from the heads
  # down, below the cells that drain to it: by the smallest fall that the DEM
  # (stored as 32-bit numbers) can hold.
  fall <- max(1e-4, max(abs(z)) * 2^-20)
  carved <- c(pmin(z, lowest_beside - fall), -Inf)
  parent <- down$parent
  for (i in order(down$level[seq_len(n)], decreasing = TRUE)) {
    below <- parent[i]
    if (carved[i] - fall < carved[below]) {
      carved[below] <- carved[i] - fall
    }
  }
  lowered <- z - carved[seq_len(n)]

  lowering <- terra::rasterize(terra::xyFromCell(dem, cell), dem, values = lowered, background = 0)
  is_step <- lowered > fall * 100
  list(
    lowering = lowering,
    share = mean(is_step),
    mean = if (any(is_step)) mean(lowered[is_step]) else 0,
    max = max(lowered)
  )
}

#' Distance of every DEM cell from the nearest mapped stream
#'
#' @param mapped `sf` lines in the CRS of `dem`.
#' @return `SpatRaster`, in map units: 0 on the cells that a mapped stream
#'   touches, `NA` where `dem` is.
#' @noRd
.distance_to_streams <- function(dem, mapped, temp_dir) {
  on_stream <- terra::rasterize(
    terra::vect(sf::st_geometry(mapped)),
    dem,
    field = 1,
    background = 0,
    touches = TRUE
  )
  .write_wbt_raster(on_stream, file.path(temp_dir, "stream_temp.tif"))
  whitebox::wbt_euclidean_distance(
    input = file.path(temp_dir, "stream_temp.tif"),
    output = file.path(temp_dir, "stream_dist.tif"),
    verbose_mode = FALSE
  )
  terra::mask(terra::rast(file.path(temp_dir, "stream_dist.tif")), dem)
}

#' How much the sloped burn lowers each cell
#'
#' `depth * (1 - distance / dist)^shape` within `dist` of a mapped stream, and
#' 0 beyond it: `depth` on the streams, falling to 0 at `dist`. With
#' `shape = 1` the fall is linear; above 1 it is steeper at the streams and
#' levels off towards `dist`.
#' @param distance `SpatRaster` from `.distance_to_streams()`.
#' @return `SpatRaster`.
#' @noRd
.slope_burn <- function(distance, dist, depth, shape) {
  depth * terra::clamp(1 - distance / dist, lower = 0, values = TRUE)^shape
}

#' Depth of the sloped burn, from the terrain across the mapped streams
#'
#' For every cell on a mapped stream, how far it lies above the lowest ground
#' beside it: the lowest of the cells within `dist` that are nearer to it than
#' to any other stream cell, which lie across the stream from it and not down
#' the stream. A burn that leaves the stream cell lower than the cell next to
#' it by that much makes the mapped stream the lowest ground there, wherever
#' beside it the lowest ground is. The cell next to the stream is itself
#' lowered, by `depth * (1 - cell / dist)^shape`, so the depth is
#' `rise / (1 - (1 - cell / dist)^shape)`, where `rise` is the `prob` quantile
#' of the rises of the stream cells above the ground beside them.
#' @param distance `SpatRaster` from `.distance_to_streams()`.
#' @return The depth, with the quantiles of the rise in `attr(, "rise")`.
#' @noRd
.estimate_burn_depth <- function(dem, distance, dist, shape, temp_dir, prob = 0.9) {
  # every cell gets the number of its nearest stream cell
  stream_id <- terra::ifel(distance == 0, terra::init(dem, "cell"), 0)
  .write_wbt_raster(stream_id, file.path(temp_dir, "stream_id.tif"))
  whitebox::wbt_euclidean_allocation(
    input = file.path(temp_dir, "stream_id.tif"),
    output = file.path(temp_dir, "stream_alloc.tif"),
    verbose_mode = FALSE
  )
  # (the tool leaves the stream cells themselves without a value)
  nearest_stream <- terra::ifel(
    distance == 0,
    stream_id,
    terra::rast(file.path(temp_dir, "stream_alloc.tif"))
  )
  lowest_of <- function(cells) {
    terra::zonal(terra::mask(dem, cells, maskvalues = 0), nearest_stream, fun = "min", na.rm = TRUE)
  }
  beside <- lowest_of(distance <= dist)
  on_stream <- lowest_of(distance == 0)
  rise <- on_stream[match(beside[, 1], on_stream[, 1]), 2] - beside[, 2]

  cell <- max(terra::res(dem))
  left_beside <- max(0, 1 - cell / dist)^shape
  depth <- unname(stats::quantile(rise, prob, na.rm = TRUE)) / (1 - left_beside)
  attr(depth, "rise") <- stats::quantile(rise, c(0.5, 0.75, 0.9, 0.95), na.rm = TRUE)
  depth
}

#' The trench burn: lower the DEM along the mapped streams
#'
#' Applies whichever of its two burns was asked for: the linear slope
#' (`burn_slope_depth`), the burn along the lines (`burn_depth`), or both, and
#' then smooths the burned DEM.
#' @noRd
.burn_trench <- function(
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

  .write_wbt_raster(
    burned,
    file.path(temp_dir, "dem_final.tif"),
    gdal = gdal_arg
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
  .write_wbt_raster(
    on_stream,
    file.path(temp_dir, "stream_temp.tif")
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
#'
#' @param breach_dist Search distance of the least-cost breaching, in cells.
#' @param gdal_arg Passed to [terra::writeRaster()] when the corrected DEM is
#'   rewritten (see `.restore_lone_cells()`).
#' @return The `breach_dist` that was used (`NULL` for the other methods).
#' @noRd
.correct_depressions <- function(
  depression_corr,
  breach_dist = NULL,
  temp_dir = whitebox::wbt_wd(),
  gdal_arg = NULL
) {
  if (depression_corr != "breach_least_cost") {
    breach_dist <- NULL
  } else if (is.null(breach_dist)) {
    breach_dist <- 100
  }
  # Each tool writes a new file, which then replaces dem_final.tif: a tool
  # that cannot write its output (it fails at times when it is to overwrite
  # its input) would otherwise leave the DEM uncorrected without an error.
  corrected <- function(file) {
    if (!file.exists(file.path(temp_dir, file))) {
      cli::cli_abort(c(
        "The depressions of the DEM could not be removed ({.val {depression_corr}}).",
        "i" = "WhiteboxTools did not write its result; see its messages above."
      ))
    }
    file
  }
  # FillDepressions and BreachDepressionsLeastCost of WhiteboxTools can stop
  # ("Error unwrapping 'output'") before they write their output: they take
  # back the DEM from their threads without waiting for the threads to end.
  # This is a matter of timing, so the tool is run again. On macOS it can fail
  # most of the time for a DEM with few pits (FillDepressions after breaching
  # failed five times in a row on CI), but a failed run stops early, after
  # finding the pits, so many tries cost little. Without its input DEM the
  # tool fails every time, and is run once.
  run_retried <- function(tool, output, dem, ..., tries = 50L) {
    if (!file.exists(file.path(temp_dir, dem))) {
      tries <- 1L
    }
    for (i in seq_len(tries)) {
      if (i < tries) {
        suppressMessages(tool(dem = dem, ..., output = output))
      } else {
        tool(dem = dem, ..., output = output)
      }
      if (file.exists(file.path(temp_dir, output))) break
    }
    corrected(output)
  }
  result <- switch(
    depression_corr,
    fill = {
      run_retried(whitebox::wbt_fill_depressions, "dem_filled.tif", dem = "dem_final.tif")
    },
    breach = {
      whitebox::wbt_breach_depressions(dem = "dem_final.tif", output = "dem_breached.tif", fill_pits = TRUE)
      # the pit filling gives `Inf` to a cell that has no neighbour
      .restore_lone_cells(corrected("dem_breached.tif"), temp_dir, gdal_arg)
    },
    breach_least_cost = {
      run_retried(
        whitebox::wbt_breach_depressions_least_cost,
        "dem_breached.tif",
        dem = "dem_final.tif",
        dist = breach_dist,
        fill = FALSE
      )
      # Depressions with no breach path within `breach_dist` are filled, so
      # that none is left. The tool's own `fill` leaves single-cell pits near
      # the edge of the DEM.
      run_retried(whitebox::wbt_fill_depressions, "dem_filled.tif", dem = "dem_breached.tif")
    }
  )
  final <- file.path(temp_dir, "dem_final.tif")
  gc(verbose = FALSE) # closes the files of rasters that are no longer used
  unlink(final)
  if (!file.rename(file.path(temp_dir, result), final)) {
    cli::cli_abort("The corrected DEM could not replace {.file {final}}.")
  }
  unlink(file.path(temp_dir, c("dem_breached.tif", "dem_filled.tif", "dem_restored.tif")))
  invisible(breach_dist)
}

#' Give the cells without a neighbour the elevation they had
#'
#' A cell with elevation whose eight neighbours are all NoData (a sliver at
#' the edge of a masked DEM) is a pit with no neighbour to be raised to: the
#' pit filling of `whitebox::wbt_breach_depressions()` sets it to `Inf`. Such
#' a cell drains nowhere, so it keeps the elevation it had in
#' `dem_final.tif`. Any other cell that is not finite is left as it is, for
#' `.check_dem_nodata()` to report.
#' @param corrected File name of the corrected DEM, in `temp_dir`.
#' @param temp_dir Folder of `corrected` and of `dem_final.tif`, the DEM
#'   before the correction.
#' @param gdal_arg Passed to [terra::writeRaster()].
#' @return The file name of the DEM to use: `corrected`, or
#'   `"dem_restored.tif"` when cells were restored.
#' @noRd
.restore_lone_cells <- function(corrected, temp_dir, gdal_arg = NULL) {
  after <- terra::rast(file.path(temp_dir, corrected))
  highest <- terra::global(after, "max", na.rm = TRUE)[[1]]
  if (!isTRUE(is.infinite(highest))) {
    return(corrected)
  }
  before <- terra::rast(file.path(temp_dir, "dem_final.tif"))
  # the cells with elevation in the 3 x 3 cells around each cell: itself only
  beside <- terra::focal(!is.na(before), w = 3, fun = "sum", na.rm = TRUE)
  lone <- !is.na(before) & beside == 1 & is.infinite(after)
  if (!isTRUE(terra::global(lone, "max", na.rm = TRUE)[[1]] > 0)) {
    return(corrected)
  }
  .write_wbt_raster(
    terra::ifel(lone, before, after),
    file.path(temp_dir, "dem_restored.tif"),
    datatype = terra::datatype(after),
    gdal = gdal_arg
  )
  "dem_restored.tif"
}

#' Extract the streams from the flow accumulation, as `dem_streams_d8.tif`
#' @noRd
.extract_streams <- function(threshold, temp_dir) {
  whitebox::wbt_extract_streams(
    flow_accum = "dem_accum_d8.tif",
    output = "dem_streams_d8.tif",
    threshold = threshold
  )
  invisible(NULL)
}

#' Remove the first order streams of `dem_streams_d8.tif` shorter than `min_length`
#' @noRd
.remove_short_streams <- function(min_length, temp_dir, verbose) {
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

#' Where the traced streams start
#'
#' @param stream_heads `"burn_streams"` for the free ends of the mapped
#'   streams (the ends that neither meet nor nearly touch another line), or
#'   points.
#' @param mapped The mapped streams (`sf` lines), or `NULL`.
#' @return Matrix of coordinates: the centres of the DEM cells of the heads.
#' @noRd
.stream_head_points <- function(
  stream_heads,
  mapped,
  dem,
  temp_dir,
  verbose = FALSE,
  call = rlang::caller_env()
) {
  if (identical(stream_heads, "burn_streams")) {
    ends <- .stream_topology(mapped, tolerance = max(terra::res(dem)), dem = dem)$ends
    is_free <- ends$type == "free"
    .say(
      verbose,
      "{sum(is_free)} free end{?s} of the mapped streams {?is a stream head/are stream heads}; {sum(!is_free)} end{?s} at gaps and unsplit junctions {?is/are} not (see {.fn check_streams})"
    )
    xy <- as.matrix(ends[is_free, c("x", "y")])
  } else {
    points <- .process_input(
      stream_heads,
      align_to = .crs_template(terra::crs(dem)),
      working_dir = temp_dir
    )
    if (!inherits(points, "SpatVector") || !terra::is.points(points)) {
      cli::cli_abort(
        "{.arg stream_heads} must be {.val burn_streams} or a layer of points.",
        call = call
      )
    }
    xy <- terra::crds(points)
  }
  cell <- unique(terra::cellFromXY(dem, xy))
  cell <- cell[!is.na(cell)]
  cell <- cell[!is.na(terra::extract(dem, cell)[, 1])]
  if (length(cell) == 0L) {
    cli::cli_abort("No stream head lies on the DEM.", call = call)
  }
  terra::xyFromCell(dem, cell)
}

#' Trace the streams down from their heads, as `dem_streams_d8.tif`
#'
#' The streams are the D8 flow paths from the heads to the edge of the DEM.
#' @param heads Matrix of coordinates from `.stream_head_points()`.
#' @return The number of heads.
#' @noRd
.trace_streams <- function(heads, dem, temp_dir, verbose) {
  seeds <- sf::st_sf(
    head = seq_len(nrow(heads)),
    geometry = .xy_sfc(heads, sf::st_crs(terra::crs(dem)))
  )
  sf::write_sf(seeds, file.path(temp_dir, "stream_heads.shp"), quiet = TRUE)
  whitebox::wbt_trace_downslope_flowpaths(
    seed_pts = "stream_heads.shp",
    d8_pntr = "dem_d8.tif",
    output = "dem_streams_traced.tif"
  )
  traced <- terra::rast(file.path(temp_dir, "dem_streams_traced.tif"))
  streams <- terra::ifel(traced > 0, 1, NA)
  names(streams) <- "dem_streams_d8"
  .write_wbt_raster(streams, file.path(temp_dir, "dem_streams_d8.tif"))
  .say(verbose, "Traced the streams below {nrow(heads)} stream head{?s}")
  nrow(heads)
}

#' Flag the traced streams that are away from every mapped stream
#'
#' Writes `dem_streams_d8_virtual.tif`: the cells of `dem_streams_d8_sub.tif`
#' farther than `virtual_dist` from the mapped streams, where the traced flow
#' path leaves them, crosses a gap in them, or runs on below their end.
#' @return The `virtual_dist` that was used (two cells by default).
#' @noRd
.flag_unmapped_streams <- function(mapped, virtual_dist, temp_dir, verbose) {
  streams <- terra::rast(file.path(temp_dir, "dem_streams_d8_sub.tif"))
  if (is.null(virtual_dist)) {
    virtual_dist <- 2 * max(terra::res(streams))
  }
  cell <- .stream_cells(streams)
  virtual <- terra::rast(streams, vals = NA_real_)
  far <- cell[.distance_to_lines(terra::xyFromCell(streams, cell), mapped) > virtual_dist]
  if (length(far) > 0L) {
    virtual[far] <- 1
  }
  names(virtual) <- "dem_streams_d8_virtual"
  .write_wbt_raster(virtual, file.path(temp_dir, "dem_streams_d8_virtual.tif"))
  .say(
    verbose,
    "{length(far)} of {length(cell)} stream cell{?s} {?is/are} away from the mapped streams (virtual)"
  )
  virtual_dist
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
  .write_wbt_raster(
    trimmed,
    temp_file("dem_streams_d8_sub.tif")
  )

  virtual <- terra::rast(trimmed, vals = NA_real_)
  if (length(filled$added) > 0L) {
    virtual[filled$added] <- 1
  }
  names(virtual) <- "dem_streams_d8_virtual"
  .write_wbt_raster(
    virtual,
    temp_file("dem_streams_d8_virtual.tif")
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
