# ── Virtual streams in a trimmed stream network (stream_keep_thresh) ────────
#
# Trimming DEM streams to the burn lines (process_flowdir(stream_keep_thresh =
# ...)) can remove a stretch *below* a kept one. The water of the kept stretch
# still follows its D8 flow path, so process_flowdir() adds that path back to
# the trimmed stream raster as virtual stream cells (.d8_fill_downstream()),
# recorded in `dem_streams_d8_virtual`. The network is then connected, and
# links, stream orders, lengths and distances are all computed on it.
# generate_vectors() flags the virtual cells in its outputs
# (.virtual_stream_attrs(), .virtual_stream_lines()), and warns about gaps in
# networks trimmed by ihydro 0.1.2 and earlier (.find_stream_gaps()).

#' Cells of a stream raster with a positive value
#' @noRd
.stream_cells <- function(r) {
  cl <- terra::cells(r)
  v <- terra::extract(r, cl)[, 1]
  cl[!is.na(v) & v > 0]
}

#' Add the D8 flow path downstream of every kept stream cell
#'
#' The downstream path of a stream cell runs on stream cells of the untrimmed
#' network, so the search is restricted to those cells.
#'
#' @param kept SpatRaster: trimmed streams (positive = stream).
#' @param streams SpatRaster: untrimmed streams on the same grid.
#' @param d8 SpatRaster: whitebox D8 pointer on the same grid.
#' @return `list(rast, added, n_added, n_dropped)`: `kept` with the added
#'   cells set to 1 and cells outside `streams` set to NA, the cell numbers of
#'   the added cells, and the numbers of added and dropped cells.
#' @noRd
.d8_fill_downstream <- function(kept, streams, d8) {
  stream_cell <- .stream_cells(streams)
  drains_to <- .d8_downstream_index(stream_cell, d8)
  kept_cell <- .stream_cells(kept)
  is_kept <- stream_cell %in% kept_cell
  # the result is a subset of `streams`
  not_a_stream <- kept_cell[!kept_cell %in% stream_cell]

  # Step downstream from the kept cells, all at once, until every path has
  # reached a cell that is kept already or has left the network
  step_down <- function(from) {
    to <- unique(drains_to[from])
    to <- to[!is.na(to)]
    to[!is_kept[to]]
  }
  added <- integer(0)
  frontier <- step_down(which(is_kept))
  while (length(frontier) > 0L) {
    is_kept[frontier] <- TRUE
    added <- c(added, frontier)
    frontier <- step_down(frontier)
  }

  # `[<-` returns an in-memory copy; `kept` is not changed
  filled <- kept
  if (length(not_a_stream) > 0L) {
    filled[not_a_stream] <- NA
  }
  if (length(added) > 0L) {
    filled[stream_cell[added]] <- 1
  }
  list(
    rast = filled,
    added = stream_cell[added],
    n_added = length(added),
    n_dropped = length(not_a_stream)
  )
}

#' Follow D8 from each start cell to the first stream cell
#'
#' @param start Cell numbers (normally a link's outlet cell).
#' @param d8,streams SpatRasters on the same grid.
#' @return `data.frame(cell, steps)`: the first stream cell reached after
#'   leaving `start` (`NA` if the flow path leaves the grid or ends in a
#'   no-flow cell first), and the number of D8 steps taken.
#' @noRd
.d8_trace_to_stream <- function(start, d8, streams) {
  nr <- terra::nrow(d8)
  nc <- terra::ncol(d8)
  cur <- start
  hit <- rep(NA_real_, length(start))
  steps <- integer(length(start))
  active <- which(!is.na(start))
  # A valid D8 pointer has no loops; the cap only guards against a bad one
  for (k in seq_len(terra::ncell(d8))) {
    if (length(active) == 0L) {
      break
    }
    nx <- .d8_next_cell(cur[active], terra::extract(d8, cur[active])[, 1], nr, nc)
    sv <- rep(NA_real_, length(nx))
    if (any(!is.na(nx))) {
      sv[!is.na(nx)] <- terra::extract(streams, nx[!is.na(nx)])[, 1]
    }
    on <- !is.na(sv) & sv > 0
    cur[active] <- nx
    steps[active] <- steps[active] + 1L
    hit[active[on]] <- nx[on]
    active <- active[!is.na(nx) & !on]
  }
  data.frame(cell = hit, steps = steps)
}

#' Find links that end at a gap of the stream network
#'
#' A link without a downstream link whose D8 flow path reaches a stream cell
#' of another link before leaving the grid.
#'
#' @param final_links Link table (one point per link, at its outlet cell).
#' @param final_points Stream points (one per stream cell) with `link_id` and
#'   `trib_id`.
#' @param d8,streams SpatRasters (D8 pointer, trimmed streams).
#' @return data.frame with `link_id`, `trib_id` of the link above the gap and
#'   `ds_link_id`, `ds_trib_id`, `gap_cells` (non-stream cells crossed); zero
#'   rows if there are no gaps.
#' @noRd
.find_stream_gaps <- function(final_links, final_points, d8, streams) {
  empty <- data.frame(
    link_id = numeric(0),
    trib_id = numeric(0),
    ds_link_id = numeric(0),
    ds_trib_id = numeric(0),
    gap_cells = integer(0)
  )
  ds <- if ("dslink_id1" %in% names(final_links)) {
    final_links$dslink_id1
  } else {
    rep(NA, nrow(final_links))
  }
  ends <- final_links[is.na(ds) & !is.na(final_links$link_id), ]
  if (nrow(ends) == 0L) {
    return(empty)
  }

  start <- terra::cells(d8, terra::vect(sf::st_geometry(ends)))[, 2]
  tr <- .d8_trace_to_stream(start, d8, streams)

  pt_cells <- terra::cells(d8, terra::vect(sf::st_geometry(final_points)))[, 2]
  m <- match(tr$cell, pt_cells)
  out <- data.frame(
    link_id = ends$link_id,
    trib_id = ends$trib_id,
    ds_link_id = final_points$link_id[m],
    ds_trib_id = final_points$trib_id[m],
    gap_cells = tr$steps - 1L
  )
  out[!is.na(out$ds_link_id) & out$ds_link_id != out$link_id, ]
}

#' Flag the virtual stream cells among the stream points
#'
#' @param final_points Stream points (one per stream cell).
#' @param virtual SpatRaster of virtual stream cells (1; `NA` elsewhere), or
#'   `NULL` when the network has none (not trimmed).
#' @return `final_points` with an integer column `virtual` (1 = the cell is a
#'   virtual stream cell, 0 = it is not).
#' @noRd
.flag_virtual_points <- function(final_points, virtual = NULL) {
  final_points$virtual <- 0L
  if (!is.null(virtual)) {
    v <- terra::extract(
      virtual,
      terra::vect(sf::st_geometry(final_points))
    )[, 2]
    final_points$virtual[!is.na(v) & v > 0] <- 1L
  }
  final_points
}

#' Virtual length of each link, and lines along its virtual cells
#'
#' Each stream cell stands for the D8 step from its centre to the centre of
#' the cell it drains to, as in `link_lngth`. The virtual length of a link is
#' the length of the steps out of its virtual cells.
#'
#' @param final_points Stream points with `link_id` and `virtual` (after any
#'   split at sampling points).
#' @param d8 SpatRaster: whitebox D8 pointer.
#' @return `list(final_points, lines)`: `final_points` with a column
#'   `virt_lngth` (the virtual length of the point's link, repeated on every
#'   point of the link, like `link_lngth`), and `lines`, an `sf` with one
#'   (multi)line per link that has virtual cells (`link_id`, `virt_lngth`), or
#'   `NULL` when there are none.
#' @noRd
.virtual_stream_attrs <- function(final_points, d8) {
  final_points$virt_lngth <- 0
  is_virtual <- !is.na(final_points$virtual) & final_points$virtual == 1L
  if (!any(is_virtual)) {
    return(list(final_points = final_points, lines = NULL))
  }

  vp <- final_points[is_virtual, ]
  cell <- terra::cells(d8, terra::vect(sf::st_geometry(vp)))[, 2]
  ptr <- terra::extract(d8, cell)[, 1]
  nxt <- .d8_next_cell(cell, ptr, terra::nrow(d8), terra::ncol(d8))
  step <- .d8_step_length(ptr, terra::res(d8))
  # a step off the grid, or out of a no-flow cell, has no line
  step[is.na(nxt)] <- 0

  len <- tapply(step, as.character(vp$link_id), sum)
  m <- match(as.character(final_points$link_id), names(len))
  final_points$virt_lngth[!is.na(m)] <- as.numeric(len)[m[!is.na(m)]]

  has_line <- !is.na(nxt)
  if (!any(has_line)) {
    return(list(final_points = final_points, lines = NULL))
  }
  from <- terra::xyFromCell(d8, cell[has_line])
  to <- terra::xyFromCell(d8, nxt[has_line])
  ids <- vp$link_id[has_line]
  geoms <- lapply(split(seq_along(ids), as.character(ids)), function(i) {
    segs <- lapply(i, function(j) rbind(from[j, ], to[j, ]))
    sf::st_line_merge(sf::st_multilinestring(segs))
  })
  lines <- sf::st_sf(
    link_id = ids[match(names(geoms), as.character(ids))],
    virt_lngth = as.numeric(len[names(geoms)]),
    geometry = sf::st_sfc(geoms, crs = sf::st_crs(final_points))
  )
  lines <- lines[order(lines$link_id), ]
  list(final_points = final_points, lines = lines)
}
