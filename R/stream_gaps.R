# ── Gaps in a trimmed stream network (stream_keep_thresh) ───────────────────
#
# Trimming DEM streams to the burn lines (process_flowdir(stream_keep_thresh =
# ...)) can remove a stretch *between* two kept stretches. The kept part above
# the gap then ends without a downstream link, although its water still flows
# by D8 into the kept link below. Two repairs are offered:
#
# - fill (process_flowdir(stream_keep_fill = TRUE)): add the D8 flow path
#   downstream of every kept stream cell to the trimmed stream raster, so gaps
#   cannot occur. Changes the network (the gap stretches become links).
# - reconnect (generate_vectors(reconnect_gaps = TRUE)): keep the network, and
#   point each link that ends at a gap to the link its D8 flow path reaches.
#   Repairs the topology only.

# Whitebox D8 pointer: value -> (row, col) offset
.wbt_d8_offsets <- rbind(
  `1` = c(-1L, 1L), # NE
  `2` = c(0L, 1L), # E
  `4` = c(1L, 1L), # SE
  `8` = c(1L, 0L), # S
  `16` = c(1L, -1L), # SW
  `32` = c(0L, -1L), # W
  `64` = c(-1L, -1L), # NW
  `128` = c(-1L, 0L) # N
)

#' Cell that each cell drains to under a whitebox D8 pointer
#'
#' @param cells Cell numbers (terra numbering: row-major, starting at 1).
#' @param ptr D8 pointer values at `cells`.
#' @param nr,nc Raster dimensions.
#' @return Cell numbers; `NA` where the pointer is 0/NA (no flow) or the flow
#'   leaves the grid.
#' @noRd
.d8_next_cell <- function(cells, ptr, nr, nc) {
  k <- match(as.integer(ptr), as.integer(rownames(.wbt_d8_offsets)))
  row <- (cells - 1) %/% nc + unname(.wbt_d8_offsets[k, 1])
  col <- (cells - 1) %% nc + unname(.wbt_d8_offsets[k, 2])
  out <- row * nc + col + 1
  out[is.na(k) | row < 0 | row >= nr | col < 0 | col >= nc] <- NA
  out
}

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
#' @return `list(rast, n_added, n_dropped)`: `kept` with the added cells set
#'   to 1 and cells outside `streams` set to NA, and the numbers of each.
#' @noRd
.d8_fill_downstream <- function(kept, streams, d8) {
  s_cells <- .stream_cells(streams)
  nxt <- match(
    .d8_next_cell(
      s_cells,
      terra::extract(d8, s_cells)[, 1],
      terra::nrow(d8),
      terra::ncol(d8)
    ),
    s_cells
  )
  k_cells <- .stream_cells(kept)
  keep <- s_cells %in% k_cells
  # Re-rasterising the kept lines can mark a few cells next to the D8 network
  # (diagonal steps). They form stray one- or two-cell links that drain
  # nowhere, so they are dropped: the result is a subset of `streams`.
  off <- k_cells[!k_cells %in% s_cells]

  step <- function(i) {
    i <- unique(nxt[i])
    i <- i[!is.na(i)]
    i[!keep[i]]
  }
  frontier <- step(which(keep))
  added <- integer(0)
  while (length(frontier) > 0L) {
    keep[frontier] <- TRUE
    added <- c(added, frontier)
    frontier <- step(frontier)
  }

  out <- kept
  # `[<-` returns an in-memory copy; `kept` is not changed
  if (length(off) > 0L) {
    out[off] <- NA
  }
  if (length(added) > 0L) {
    out[s_cells[added]] <- 1
  }
  list(rast = out, n_added = length(added), n_dropped = length(off))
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

#' Point links that end at a gap to the link their D8 flow path reaches
#'
#' Sets `dslink_id1`/`dstrib_id1` of the link above the gap, and adds it to
#' the first free `uslink_id*`/`ustrib_id*` slot of the receiving link.
#'
#' @param final_links Link table.
#' @param gaps Output of `.find_stream_gaps()`.
#' @return `final_links`, updated.
#' @noRd
.reconnect_stream_gaps <- function(final_links, gaps) {
  if (nrow(gaps) == 0L) {
    return(final_links)
  }
  for (nm in c("dslink_id1", "dstrib_id1", "uslink_id1", "ustrib_id1")) {
    if (!nm %in% names(final_links)) {
      final_links[[nm]] <- NA_real_
    }
  }

  i <- match(gaps$link_id, final_links$link_id)
  final_links$dslink_id1[i] <- gaps$ds_link_id
  final_links$dstrib_id1[i] <- gaps$ds_trib_id

  for (g in seq_len(nrow(gaps))) {
    r <- match(gaps$ds_link_id[g], final_links$link_id)
    us_cols <- grep("^uslink_id[0-9]+$", names(final_links), value = TRUE)
    us_cols <- us_cols[order(as.integer(sub("^uslink_id", "", us_cols)))]
    free <- us_cols[is.na(unlist(sf::st_drop_geometry(final_links)[r, us_cols]))]
    slot <- if (length(free) > 0L) {
      sub("^uslink_id", "", free[1])
    } else {
      as.character(length(us_cols) + 1L)
    }
    us_nm <- paste0("uslink_id", slot)
    ut_nm <- paste0("ustrib_id", slot)
    for (nm in c(us_nm, ut_nm)) {
      if (!nm %in% names(final_links)) {
        final_links[[nm]] <- NA_real_
      }
    }
    final_links[[us_nm]][r] <- gaps$link_id[g]
    final_links[[ut_nm]][r] <- gaps$trib_id[g]
  }
  final_links
}
