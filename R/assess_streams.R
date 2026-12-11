#' Compare the derived streams with the mapped streams
#'
#' Measures how well the stream network derived from the DEM follows a mapped
#' stream layer, and how much the DEM was changed to get there. Use it to
#' judge a stream burn, or to compare the settings of [process_flowdir()].
#'
#' @details
#' The mapped streams are projected to the CRS of the network and clipped to
#' its extent. Two lengths are compared, each within `tolerance`:
#' - the share of the **mapped** stream length that has a derived stream cell
#'   within `tolerance` (measured to the cell centres); what is left over is
#'   mapped stream that the network misses;
#' - the share of the **derived** stream length that lies within `tolerance`
#'   of a mapped stream; what is left over is derived stream with no mapped
#'   stream beside it. This share is low, and not a fault, when the network
#'   is denser than the mapping.
#'
#' The length of a derived stream is the length of the D8 steps out of its
#' cells, as in `link_lngth`.
#'
#' These measure agreement with the mapped streams, not correctness: where the
#' mapped streams are wrong, a closer match is not a better network. A deep
#' burn always matches well, so the change of the DEM (`dem_final` less
#' `dem_raw`) is reported with it. That change includes the depression
#' correction.
#'
#' @param input An `ihydro` object from [process_flowdir()] or
#'   [process_hydrology()].
#' @param streams Mapped streams: a file path, or an `sf`, `SpatVector` or
#'   `PackedSpatVector` of lines. Normally the `burn_streams` of
#'   [process_flowdir()].
#' @param tolerance Numeric. Distance, in map units, within which a derived
#'   and a mapped stream count as the same stream. Default: two cells.
#' @param layer Character. The stream raster to assess: `"dem_streams_d8_sub"`
#'   (default; the streams the network is built from) or `"dem_streams_d8"`.
#'
#' @return A list of class `ihydro_stream_assessment`, with a `print()`
#'   method:
#' - `summary`: a one-row data frame with
#'   - `mapped_length`, `mapped_matched`: length of the mapped streams, and
#'     the share of it with a derived stream within `tolerance`;
#'   - `stream_length`, `stream_matched`: length of the derived streams, and
#'     the share of it within `tolerance` of a mapped stream;
#'   - `offset_median`, `offset_p90`: median and 90th percentile of the
#'     distance from the matched mapped streams to the nearest derived stream
#'     cell;
#'   - `virtual_length`: length of the virtual streams (0 if there are none);
#'   - `dem_changed`: share of the DEM cells changed by more than 0.001;
#'   - `dem_mean_change`: mean absolute change, over all cells;
#'   - `dem_max_lowered`, `dem_max_raised`: the largest changes;
#' - `mapped_unmatched`: an `sf` of the stretches of mapped stream with no
#'   derived stream within `tolerance` (`feature`, `length`);
#' - `stream_unmatched`: an `sf` of the stretches of derived stream farther
#'   than `tolerance` from every mapped stream (`length`);
#' - `tolerance`.
#'
#' @seealso [check_streams()] for problems in the mapped streams themselves.
#'
#' @examples
#' \dontrun{
#' flowdir <- process_flowdir(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   output_filename = file.path(tempdir(), "flowdir.gpkg")
#' )
#'
#' assessed <- assess_streams(flowdir, ex_data("streams.shp"))
#' assessed
#'
#' # Mapped streams the network misses
#' plot(sf::st_geometry(assessed$mapped_unmatched), col = "red")
#' }
#'
#' @export
assess_streams <- function(
  input,
  streams,
  tolerance = NULL,
  layer = c("dem_streams_d8_sub", "dem_streams_d8")
) {
  .check_ihydro(input)
  layer <- rlang::arg_match(layer)
  .check_ihydro_layer(input, layer)
  temp_dir <- .ensure_temp_dir(NULL)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)

  d8 <- read_ihydro(input, "dem_d8")
  stream_rast <- read_ihydro(input, layer)
  res <- terra::res(d8)
  if (is.null(tolerance)) {
    tolerance <- 2 * max(res)
  }
  if (!is.numeric(tolerance) || length(tolerance) != 1L || is.na(tolerance) || tolerance <= 0) {
    cli::cli_abort("{.arg tolerance} must be a single number > 0.")
  }
  lines <- .read_stream_lines(streams, grid = d8, temp_dir = temp_dir)
  crs <- sf::st_crs(lines)

  # ── Both networks as short steps with a length ───────────────────────────
  mapped <- .line_steps(lines, max_length = min(res))
  cell <- .stream_cells(stream_rast)
  pointer <- terra::extract(d8, cell)[, 1]
  drains_to <- .d8_next_cell(cell, pointer, terra::nrow(d8), terra::ncol(d8))
  step <- .d8_step_length(pointer, res)
  step[is.na(drains_to)] <- 0 # off the grid: no step
  centre <- terra::xyFromCell(d8, cell)

  # ── Distance from each to the other ──────────────────────────────────────
  mapped$distance <- Inf
  from_mapped <- rep(Inf, length(cell))
  if (length(cell) > 0L) {
    centres <- .xy_sfc(centre, crs)
    nearest_cell <- sf::st_nearest_feature(.xy_sfc(mapped[, c("xm", "ym")], crs), centres)
    mapped$distance <- sqrt(
      (mapped$xm - centre[nearest_cell, 1])^2 + (mapped$ym - centre[nearest_cell, 2])^2
    )
    from_mapped <- .distance_to_lines(centre, lines)
  }
  mapped$matched <- mapped$distance <= tolerance
  stream_matched <- from_mapped <= tolerance

  share <- function(length, matched) {
    if (sum(length) > 0) sum(length[matched]) / sum(length) else NA_real_
  }
  offset <- .weighted_quantile(
    mapped$distance[mapped$matched],
    mapped$length[mapped$matched],
    probs = c(0.5, 0.9)
  )

  virtual_length <- 0
  if (layer == "dem_streams_d8_sub" && "dem_streams_d8_virtual" %in% ihydro_layers(input)$layer_name) {
    is_virtual <- cell %in% .stream_cells(read_ihydro(input, "dem_streams_d8_virtual"))
    virtual_length <- sum(step[is_virtual])
  }

  summary <- data.frame(
    mapped_length = sum(mapped$length),
    mapped_matched = share(mapped$length, mapped$matched),
    stream_length = sum(step),
    stream_matched = share(step, stream_matched),
    offset_median = offset[1],
    offset_p90 = offset[2],
    virtual_length = virtual_length,
    .dem_change(input),
    row.names = NULL
  )

  structure(
    list(
      summary = summary,
      mapped_unmatched = .unmatched_mapped(mapped, crs),
      stream_unmatched = .unmatched_streams(
        from = centre[!stream_matched, , drop = FALSE],
        to = terra::xyFromCell(d8, drains_to[!stream_matched]),
        crs = crs
      ),
      tolerance = tolerance
    ),
    class = "ihydro_stream_assessment"
  )
}

#' @export
print.ihydro_stream_assessment <- function(x, ...) {
  s <- x$summary
  pct <- function(share) if (is.na(share)) "NA" else paste0(round(100 * share), "%")
  num <- function(value, digits = 3) format(signif(value, digits), big.mark = ",")
  cli::cli_text("{.strong Derived and mapped streams}, within {num(x$tolerance)} map units")
  cli::cli_bullets(c(
    "*" = "Mapped streams with a derived stream: {pct(s$mapped_matched)} of {num(s$mapped_length, 4)}",
    "*" = "Derived streams along a mapped stream: {pct(s$stream_matched)} of {num(s$stream_length, 4)}",
    "*" = "Offset of the matched streams: median {num(s$offset_median)}, 90th percentile {num(s$offset_p90)}",
    if (s$virtual_length > 0) c("*" = "Virtual streams: {num(s$virtual_length, 4)}")
  ))
  cli::cli_text("{.strong Change of the DEM} (burn and depression correction)")
  cli::cli_bullets(c(
    "*" = "Cells changed: {pct(s$dem_changed)}; mean change {num(s$dem_mean_change)}",
    "*" = "Largest: lowered by {num(s$dem_max_lowered)}, raised by {num(s$dem_max_raised)}"
  ))
  invisible(x)
}


# ── Helpers ──────────────────────────────────────────────────────────────────

#' Points as an `sfc` from a two-column matrix or data frame
#' @noRd
.xy_sfc <- function(xy, crs) {
  xy <- as.data.frame(xy)
  names(xy) <- c("x", "y")
  sf::st_as_sfc(sf::st_as_sf(xy, coords = c("x", "y"), crs = crs))
}

#' Distance from each point to the nearest line
#'
#' @param xy Matrix of coordinates, in the CRS of `lines`.
#' @param lines `sf` or `sfc` of lines.
#' @return Numeric vector, one distance per point.
#' @noRd
.distance_to_lines <- function(xy, lines) {
  if (nrow(xy) == 0L) {
    return(numeric(0))
  }
  geom <- sf::st_geometry(lines)
  points <- .xy_sfc(xy, sf::st_crs(geom))
  nearest <- sf::st_nearest_feature(points, geom)
  as.numeric(sf::st_distance(points, geom[nearest], by_element = TRUE))
}

#' Cut lines into steps no longer than `max_length`
#'
#' @param lines `sf` of `LINESTRING`s with `feature` and `line_id`.
#' @return A data frame with one row per step, in order along each line:
#'   `feature`, `line_id`, the ends (`x0`, `y0`, `x1`, `y1`) and the middle
#'   (`xm`, `ym`) of the step, and its `length`.
#' @noRd
.line_steps <- function(lines, max_length) {
  dense <- sf::st_segmentize(sf::st_geometry(lines), dfMaxLength = max_length)
  coords <- sf::st_coordinates(dense)
  of_line <- coords[, "L1"]
  first <- which(!duplicated(of_line))
  last <- which(!duplicated(of_line, fromLast = TRUE))
  start <- setdiff(seq_len(nrow(coords)), last)
  end <- setdiff(seq_len(nrow(coords)), first)
  steps <- data.frame(
    feature = lines$feature[of_line[start]],
    line_id = lines$line_id[of_line[start]],
    x0 = coords[start, "X"],
    y0 = coords[start, "Y"],
    x1 = coords[end, "X"],
    y1 = coords[end, "Y"]
  )
  steps$xm <- (steps$x0 + steps$x1) / 2
  steps$ym <- (steps$y0 + steps$y1) / 2
  steps$length <- sqrt((steps$x1 - steps$x0)^2 + (steps$y1 - steps$y0)^2)
  steps
}

#' Quantiles of `x`, each value weighted by `w`
#' @noRd
.weighted_quantile <- function(x, w, probs) {
  if (length(x) == 0L || sum(w) <= 0) {
    return(rep(NA_real_, length(probs)))
  }
  by_value <- order(x)
  x <- x[by_value]
  cumulative <- cumsum(w[by_value]) / sum(w)
  vapply(probs, function(p) x[which(cumulative >= p)[1]], numeric(1))
}

#' How much the conditioned DEM differs from the input DEM
#' @return One-row data frame: `dem_changed`, `dem_mean_change`,
#'   `dem_max_lowered`, `dem_max_raised`.
#' @noRd
.dem_change <- function(input) {
  change <- read_ihydro(input, "dem_final") - read_ihydro(input, "dem_raw")
  stat <- function(x, fun) terra::global(x, fun, na.rm = TRUE)[[1]]
  data.frame(
    dem_changed = stat(abs(change) > 0.001, "mean"),
    dem_mean_change = stat(abs(change), "mean"),
    dem_max_lowered = max(0, -stat(change, "min")),
    dem_max_raised = max(0, stat(change, "max"))
  )
}

#' The stretches of mapped stream without a derived stream beside them
#'
#' Consecutive unmatched steps of a line make one stretch.
#' @param mapped Steps from `.line_steps()`, with `matched`.
#' @return `sf` of lines with `feature` and `length`.
#' @noRd
.unmatched_mapped <- function(mapped, crs) {
  # a stretch starts at an unmatched step that does not follow one on its line
  follows <- c(FALSE, mapped$line_id[-1] == mapped$line_id[-nrow(mapped)] & !mapped$matched[-nrow(mapped)])
  stretch <- cumsum(!mapped$matched & !follows)
  unmatched <- which(!mapped$matched)
  pieces <- split(unmatched, stretch[unmatched])
  geometry <- lapply(pieces, function(i) {
    sf::st_linestring(rbind(
      c(mapped$x0[i[1]], mapped$y0[i[1]]),
      cbind(mapped$x1[i], mapped$y1[i])
    ))
  })
  sf::st_sf(
    feature = vapply(pieces, function(i) mapped$feature[i[1]], numeric(1)),
    length = vapply(pieces, function(i) sum(mapped$length[i]), numeric(1)),
    geometry = sf::st_sfc(unname(geometry), crs = crs)
  )
}

#' The stretches of derived stream away from every mapped stream
#'
#' @param from,to Matrices: centres of the unmatched stream cells, and of the
#'   cells they drain to (`NA` where they drain off the grid).
#' @return `sf` of lines with `length`, one per connected stretch.
#' @noRd
.unmatched_streams <- function(from, to, crs) {
  has_step <- !is.na(to[, 1])
  from <- from[has_step, , drop = FALSE]
  to <- to[has_step, , drop = FALSE]
  if (nrow(from) == 0L) {
    return(sf::st_sf(length = numeric(0), geometry = sf::st_sfc(crs = crs)))
  }
  steps <- lapply(seq_len(nrow(from)), function(i) rbind(from[i, ], to[i, ]))
  merged <- sf::st_line_merge(sf::st_sfc(sf::st_multilinestring(steps), crs = crs))
  stretches <- suppressWarnings(
    sf::st_cast(sf::st_cast(merged, "MULTILINESTRING"), "LINESTRING")
  )
  sf::st_sf(length = as.numeric(sf::st_length(stretches)), geometry = stretches)
}
