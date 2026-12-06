# ── D8 flow directions ───────────────────────────────────────────────────────
#
# The one place that knows how WhiteboxTools encodes a D8 pointer. Everything
# that follows the flow from cell to cell (virtual streams, the links above
# and below a link, the pieces a link is cut into for trimming) goes through
# these functions.

# Whitebox D8 pointer: value -> (row, col) offset of the cell it points to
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

#' Length of the D8 step out of each cell
#'
#' @param ptr Whitebox D8 pointer values.
#' @param res Raster resolution, `c(x, y)`.
#' @return Distance from the cell's centre to the centre of the cell it drains
#'   to; 0 where the pointer is 0/NA (no flow).
#' @noRd
.d8_step_length <- function(ptr, res) {
  k <- match(as.integer(ptr), as.integer(rownames(.wbt_d8_offsets)))
  out <- sqrt(
    (.wbt_d8_offsets[k, 1] * res[2])^2 + (.wbt_d8_offsets[k, 2] * res[1])^2
  )
  out[is.na(k)] <- 0
  unname(out)
}

#' The stream cell that each stream cell drains to
#'
#' @param cells Cell numbers of the stream cells.
#' @param d8 `SpatRaster`: whitebox D8 pointer.
#' @return For each of `cells`, the position in `cells` of the cell it drains
#'   to; `NA` where it drains to a cell that is not in `cells`, off the grid,
#'   or nowhere.
#' @noRd
.d8_downstream_index <- function(cells, d8) {
  drains_to <- .d8_next_cell(
    cells,
    terra::extract(d8, cells)[, 1],
    terra::nrow(d8),
    terra::ncol(d8)
  )
  match(drains_to, cells)
}
