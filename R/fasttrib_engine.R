# ── Attribute engine for fasttrib_points() ────────────────────────────────────
#
# Every statistic fasttrib_points() returns except lumped medians/quantiles is
# a function of sums that are additive over cells:
#   lumped, numeric layer x:    n, sum(x - c), sum((x - c)^2), min, max
#   lumped, categorical x:      sum(x)
#   weight w, numeric x:        W = sum(w), A = sum(w (x - c)), B = sum(w (x - c)^2),
#                               M = #(w > 0)          (cells with x and w present)
#   weight w, categorical x:    sum(w x), and sum(w) over cells with w present
# (c is a fixed per-layer shift that keeps the second moments well conditioned).
# They are computed per subbasin with one grouped sum (rowsum) per block of
# cells, and summed over each target's upstream subbasins with a sparse
# (target x subbasin) matrix product. Outlet weights (iFLO, HAiFLO) are done
# one unnested group at a time, on the group's window.

#' Rasterize subbasins to an integer index raster
#'
#' Cell-centre rule (`terra::rasterize()`). Cell value = position of the
#' subbasin's `link_id` in `sub_ids`. Also returns each subbasin's bounding
#' box (rows in `sub_ids` order; columns xmin, ymin, xmax, ymax).
#' @noRd
.rasterize_subbasins <- function(db_fp, sub_ids, template, path) {
  sub_ids <- as.character(sub_ids)
  subb <- sf::read_sf(
    db_fp,
    query = .build_sql_in("Subbasins_poly", "link_id", sub_ids)
  )
  # stored as a number: as.character() would spell link 100000 as "1e+05"
  subb$link_id <- .link_id_chr(subb$link_id)
  subb$sb_idx <- match(subb$link_id, sub_ids)
  subb <- subb[!is.na(subb$sb_idx), ]

  r <- terra::rasterize(terra::vect(subb), template, field = "sb_idx")
  names(r) <- ".sb"
  # The NoData value is given: terra records none for a raster it holds in a
  # file (any large one), and the cells outside the subbasins would then be
  # read back as a subbasin with the lowest integer as its index.
  terra::writeRaster(
    r,
    path,
    overwrite = TRUE,
    datatype = "INT4S",
    NAflag = -2147483648,
    gdal = c("COMPRESS=NONE")
  )

  bb <- matrix(
    NA_real_,
    length(sub_ids),
    4,
    dimnames = list(NULL, c("xmin", "ymin", "xmax", "ymax"))
  )
  if (nrow(subb) > 0L) {
    fb <- t(vapply(
      sf::st_geometry(subb),
      function(g) as.numeric(sf::st_bbox(g)),
      numeric(4)
    ))
    bb[, 1] <- .group_apply(fb[, 1], subb$sb_idx, length(sub_ids), min)
    bb[, 2] <- .group_apply(fb[, 2], subb$sb_idx, length(sub_ids), min)
    bb[, 3] <- .group_apply(fb[, 3], subb$sb_idx, length(sub_ids), max)
    bb[, 4] <- .group_apply(fb[, 4], subb$sb_idx, length(sub_ids), max)
  }
  list(path = path, bbox = bb)
}

#' Apply `fun` per group; result has one value per group 1..n (NA if empty)
#' @noRd
.group_apply <- function(x, g, n, fun) {
  out <- rep(NA_real_, n)
  if (length(x) == 0L) {
    return(out)
  }
  v <- tapply(x, g, fun)
  out[as.integer(names(v))] <- as.numeric(v)
  out
}

#' Window (xmin, xmax, ymin, ymax) covering the given subbasins
#' @noRd
.window_of <- function(bbox, sb_idx) {
  b <- bbox[sb_idx, , drop = FALSE]
  c(
    min(b[, 1], na.rm = TRUE),
    max(b[, 3], na.rm = TRUE),
    min(b[, 2], na.rm = TRUE),
    max(b[, 4], na.rm = TRUE)
  )
}

#' Per-cell contributions to the additive sums, one column per sum
#'
#' `vals`: matrix of cell values with columns `numb`, `cat` and `wts`.
#' @noRd
.block_contrib <- function(vals, numb, cat, wts, shift, lumped) {
  n <- nrow(vals)
  out <- list(n_cells = rep(1, n))
  X <- list()
  OK <- list()
  for (v in c(numb, cat)) {
    x <- vals[, v]
    ok <- !is.na(x)
    x[!ok] <- 0
    if (v %in% numb) {
      x[ok] <- x[ok] - shift[[v]]
    }
    X[[v]] <- x
    OK[[v]] <- ok
  }
  if (lumped) {
    for (v in numb) {
      out[[paste("n", v, sep = "|")]] <- as.numeric(OK[[v]])
      out[[paste("a", v, sep = "|")]] <- X[[v]]
      out[[paste("b", v, sep = "|")]] <- X[[v]]^2
    }
    for (v in cat) {
      out[[paste("s", v, sep = "|")]] <- X[[v]]
    }
  }
  for (s in wts) {
    w <- vals[, s]
    w[is.na(w)] <- 0
    out[[paste("sw", s, sep = "|")]] <- w
    for (v in numb) {
      ww <- w * OK[[v]]
      wx <- ww * X[[v]]
      out[[paste("W", v, s, sep = "|")]] <- ww
      out[[paste("A", v, s, sep = "|")]] <- wx
      out[[paste("B", v, s, sep = "|")]] <- wx * X[[v]]
      out[[paste("M", v, s, sep = "|")]] <- as.numeric(ww > 0)
    }
    for (v in cat) {
      out[[paste("Aw", v, s, sep = "|")]] <- w * X[[v]]
    }
  }
  m <- matrix(unlist(out, use.names = FALSE), nrow = n, ncol = length(out))
  colnames(m) <- names(out)
  m
}

#' Additive sums per subbasin over the cells of `stack`
#'
#' `stack` holds a `.sb` layer (subbasin index, see `.rasterize_subbasins()`),
#' the LOI layers and the weight layers (named by scheme). Rows are read in
#' blocks of about `block_cells` cells. If `need_w`, only cells with at least
#' one weight are used (outlet weights: the group's footprint).
#'
#' @return list(sums = n_sub x K matrix, min, max = n_sub x length(numb)
#'   matrices, NA where a subbasin has no value).
#' @noRd
.subbasin_sums <- function(
  stack,
  n_sub,
  numb,
  cat,
  wts,
  shift,
  lumped,
  rows = c(1L, terra::nrow(stack)),
  block_cells = 1e6,
  need_w = FALSE
) {
  empty <- matrix(
    numeric(0),
    0,
    length(c(numb, cat, wts)),
    dimnames = list(NULL, c(numb, cat, wts))
  )
  k0 <- .block_contrib(empty, numb, cat, wts, shift, lumped)
  acc <- matrix(0, n_sub, ncol(k0), dimnames = list(NULL, colnames(k0)))
  mn <- mx <- matrix(NA_real_, n_sub, length(numb), dimnames = list(NULL, numb))

  block_rows <- max(1L, floor(block_cells / terra::ncol(stack)))
  starts <- seq(rows[[1]], rows[[2]], by = block_rows)

  for (r0 in starts) {
    nr <- min(block_rows, rows[[2]] - r0 + 1L)
    vals <- terra::values(stack, row = r0, nrows = nr, mat = TRUE)
    g <- vals[, ".sb"]
    keep <- !is.na(g)
    if (need_w && length(wts) > 0L) {
      keep <- keep & rowSums(!is.na(vals[, wts, drop = FALSE])) > 0
    }
    if (!any(keep)) {
      next
    }
    vals <- vals[keep, , drop = FALSE]
    g <- as.integer(g[keep])

    r <- rowsum(
      .block_contrib(vals, numb, cat, wts, shift, lumped),
      g,
      reorder = FALSE
    )
    ix <- as.integer(rownames(r))
    acc[ix, ] <- acc[ix, , drop = FALSE] + r

    if (lumped) {
      for (v in numb) {
        ok <- !is.na(vals[, v])
        if (!any(ok)) next
        bmn <- tapply(vals[ok, v], g[ok], min)
        bmx <- tapply(vals[ok, v], g[ok], max)
        j <- as.integer(names(bmn))
        mn[j, v] <- pmin(mn[j, v], as.numeric(bmn), na.rm = TRUE)
        mx[j, v] <- pmax(mx[j, v], as.numeric(bmx), na.rm = TRUE)
      }
    }
  }
  list(sums = acc, min = mn, max = mx)
}

#' Worker: additive sums for a block of rows or a window (for futures)
#' @noRd
.sums_worker <- carrier::crate(
  function(
    sb_path,
    loi_path,
    idw_path,
    wts_layers,
    numb,
    cat,
    wts,
    shift,
    lumped,
    n_sub,
    keep_sub,
    rows = NULL,
    window = NULL,
    need_w = FALSE,
    block_cells = 1e6,
    temp_dir,
    n_cores = 1L,
    progressor = NULL
  ) {
    # A crate sees only base R and its arguments: reach ihydro's internal
    # helpers through its namespace (the worker loads ihydro)
    ns <- asNamespace("ihydro")
    temp_dir_sub <- file.path(temp_dir, basename(tempfile()))
    dir.create(temp_dir_sub, recursive = TRUE, showWarnings = FALSE)
    old_terra_opts <- ns$.set_terra_options(
      n_cores = n_cores,
      temp_dir = temp_dir_sub,
      verbose = FALSE
    )
    on.exit(
      suppressWarnings(
        terra::tmpFiles(current = TRUE, orphan = FALSE, old = FALSE, remove = TRUE)
      ),
      add = TRUE
    )
    on.exit(ns$.restore_terra_options(old_terra_opts), add = TRUE)
    on.exit(
      suppressWarnings(unlink(temp_dir_sub, recursive = TRUE, force = TRUE)),
      add = TRUE
    )

    lyrs <- list(terra::rast(sb_path))
    if (length(c(numb, cat)) > 0L) {
      lyrs <- c(lyrs, list(terra::subset(terra::rast(loi_path), c(numb, cat))))
    }
    for (i in seq_along(wts)) {
      w <- terra::rast(idw_path, wts_layers[[i]])
      names(w) <- wts[[i]]
      lyrs <- c(lyrs, list(w))
    }
    stack <- terra::rast(lyrs)
    names(stack)[1] <- ".sb"

    if (!is.null(window)) {
      win <- terra::align(terra::ext(window), stack, snap = "out")
      win <- terra::intersect(win, terra::ext(stack))
      stack <- terra::crop(stack, win, snap = "out")
    }
    if (is.null(rows)) {
      rows <- c(1L, terra::nrow(stack))
    }

    res <- ns$.subbasin_sums(
      stack = stack,
      n_sub = n_sub,
      numb = numb,
      cat = cat,
      wts = wts,
      shift = shift,
      lumped = lumped,
      rows = rows,
      block_cells = block_cells,
      need_w = need_w
    )

    if (!is.null(progressor)) {
      progressor()
    }

    list(
      keep_sub = keep_sub,
      sums = res$sums[keep_sub, , drop = FALSE],
      min = res$min[keep_sub, , drop = FALSE],
      max = res$max[keep_sub, , drop = FALSE]
    )
  }
)

#' A fixed shift per numeric layer (near its mean) for well-conditioned moments
#' @noRd
.layer_shifts <- function(loi_path, numb) {
  if (length(numb) == 0L) {
    return(stats::setNames(numeric(0), character(0)))
  }
  r <- terra::subset(terra::rast(loi_path), numb)
  # As a raster, so values come back as a matrix in layer order: a data.frame
  # would rename layers such as "landuse@PERMANENT"
  s <- terra::spatSample(r, size = 1e4, method = "regular", as.raster = TRUE)
  s <- colMeans(terra::values(s, mat = TRUE), na.rm = TRUE)
  s[!is.finite(s)] <- 0
  stats::setNames(as.numeric(s), numb)
}

#' Catchment statistics from summed (target-level) quantities
#'
#' Lumped SD/variance: sample (n - 1). Distance-weighted SD/variance:
#' `sum(w (x - mu)^2) / (W (M - 1) / M)`, as `hydroweight::hydroweight_attributes()`
#' (`distwtd_sd`); with equal weights this is the sample SD. A variance of 0
#' stays 0; it is `NA` with fewer than two cells (or no weight).
#' @noRd
.catchment_stats <- function(
  sums,
  tmin,
  tmax,
  numb,
  cat,
  weighting_scheme,
  loi_numeric_stats,
  shift
) {
  col <- function(...) sums[, paste(..., sep = "|")]
  na_if <- function(x, cond) {
    x[cond] <- NA_real_
    x
  }
  res <- list()

  if ("lumped" %in% weighting_scheme) {
    for (v in numb) {
      n <- col("n", v)
      a <- col("a", v)
      b <- col("b", v)
      vr <- pmax(b - a^2 / n, 0) / (n - 1)
      vr <- na_if(vr, n < 2)
      if ("mean" %in% loi_numeric_stats) {
        res[[paste0(v, "_lumped_mean")]] <- na_if(shift[[v]] + a / n, n == 0)
      }
      if ("sd" %in% loi_numeric_stats) {
        res[[paste0(v, "_lumped_sd")]] <- sqrt(vr)
      }
      if ("variance" %in% loi_numeric_stats) {
        res[[paste0(v, "_lumped_variance")]] <- vr
      }
      if ("min" %in% loi_numeric_stats) {
        res[[paste0(v, "_lumped_min")]] <- tmin[, v]
      }
      if ("max" %in% loi_numeric_stats) {
        res[[paste0(v, "_lumped_max")]] <- tmax[, v]
      }
      if ("sum" %in% loi_numeric_stats) {
        res[[paste0(v, "_lumped_sum")]] <- na_if(a + n * shift[[v]], n == 0)
      }
    }
    for (v in cat) {
      nc <- sums[, "n_cells"]
      res[[paste0(v, "_lumped_prop")]] <- na_if(col("s", v) / nc, nc == 0)
    }
  }

  for (s in intersect(weighting_scheme, c("iFLS", "HAiFLS", "iFLO", "HAiFLO"))) {
    for (v in numb) {
      W <- col("W", v, s)
      A <- col("A", v, s)
      B <- col("B", v, s)
      M <- col("M", v, s)
      vr <- pmax(B - A^2 / W, 0) / (W * (M - 1) / M)
      vr <- na_if(vr, M < 2 | !(W > 0))
      if ("mean" %in% loi_numeric_stats) {
        res[[paste0(v, "_", s, "_mean")]] <- na_if(shift[[v]] + A / W, !(W > 0))
      }
      if ("sd" %in% loi_numeric_stats) {
        res[[paste0(v, "_", s, "_sd")]] <- sqrt(vr)
      }
      if ("variance" %in% loi_numeric_stats) {
        res[[paste0(v, "_", s, "_variance")]] <- vr
      }
      if ("sum" %in% loi_numeric_stats) {
        res[[paste0(v, "_", s, "_sum")]] <- na_if(A + W * shift[[v]], !(W > 0))
      }
    }
    for (v in cat) {
      sw <- col("sw", s)
      res[[paste0(v, "_", s, "_prop")]] <- na_if(col("Aw", v, s) / sw, !(sw > 0))
    }
  }
  tibble::as_tibble(lapply(res, as.numeric))
}

#' Catchment attributes for all targets (all statistics except medians and
#' quantiles)
#'
#' @param pairs data.frame(target, subbasin): each target's upstream subbasins.
#' @param targets data.frame(link_id, unn_group).
#' @noRd
.catchment_attributes <- function(
  db_fp,
  pairs,
  targets,
  loi_path,
  idw_path,
  numb,
  cat,
  weighting_scheme,
  loi_numeric_stats,
  template,
  temp_dir,
  mem_fraction = 0.5,
  n_cores = 1L,
  verbose = FALSE
) {
  ws_S <- intersect(c("iFLS", "HAiFLS"), weighting_scheme)
  ws_O <- intersect(c("iFLO", "HAiFLO"), weighting_scheme)
  lumped <- "lumped" %in% weighting_scheme

  pairs$target <- as.character(pairs$target)
  pairs$subbasin <- as.character(pairs$subbasin)
  sub_ids <- unique(pairs$subbasin)
  n_sub <- length(sub_ids)
  n_t <- nrow(targets)
  pairs$i <- match(pairs$target, targets$link_id)
  pairs$j <- match(pairs$subbasin, sub_ids)
  pairs <- pairs[!is.na(pairs$i), ]

  sb <- .rasterize_subbasins(
    db_fp,
    sub_ids,
    template,
    file.path(temp_dir, "subb_idx_attr.tif")
  )
  shift <- .layer_shifts(loi_path, numb)

  n_lyr <- 1L + length(numb) + length(cat) + length(c(ws_S, ws_O))
  n_sums <- 1L + lumped * (3L * length(numb) + length(cat)) +
    length(c(ws_S, ws_O)) * (1L + 4L * length(numb) + length(cat))
  block_cells <- .max_cells_in_memory_helper(
    n_cores = n_cores,
    mem_fraction = mem_fraction,
    ncol = 2L * (n_lyr + n_sums)
  )

  base_args <- list(
    sb_path = sb$path,
    loi_path = loi_path,
    idw_path = idw_path,
    numb = numb,
    cat = cat,
    shift = shift,
    n_sub = n_sub,
    block_cells = block_cells,
    temp_dir = temp_dir,
    n_cores = 1L
  )

  P <- Matrix::sparseMatrix(
    i = pairs$i,
    j = pairs$j,
    x = 1,
    dims = c(n_t, n_sub)
  )

  # ── Lumped and stream-targeted weights: row chunks of the whole grid ──────
  n_rows <- terra::nrow(template)
  n_chunks <- max(1L, min(n_rows, 2L * as.integer(n_cores)))
  bounds <- unique(round(seq(0, n_rows, length.out = n_chunks + 1L)))
  chunk_args <- lapply(seq_len(length(bounds) - 1L), function(k) {
    a <- base_args
    if (!lumped && length(ws_S) == 0L) {
      # only the cell counts are needed from the full grid
      a$numb <- character(0)
      a$cat <- character(0)
    }
    a$wts_layers <- as.list(ws_S)
    a$wts <- ws_S
    a$lumped <- lumped
    a$keep_sub <- seq_len(n_sub)
    a$rows <- c(bounds[[k]] + 1L, bounds[[k + 1L]])
    a
  })

  # ── Outlet weights: one unnested group at a time, on the group's window ───
  grp_args <- list()
  if (length(ws_O) > 0L) {
    for (g in unique(targets$unn_group)) {
      tg <- targets$link_id[targets$unn_group == g]
      jj <- unique(pairs$j[pairs$target %in% tg])
      jj <- jj[!is.na(sb$bbox[jj, 1])]
      if (length(jj) == 0L) next
      a <- base_args
      a$wts_layers <- as.list(paste0(ws_O, "_unn_group", g))
      a$wts <- ws_O
      a$cat <- cat
      a$lumped <- FALSE
      a$keep_sub <- jj
      a$window <- .window_of(sb$bbox, jj)
      a$need_w <- TRUE
      a$unn_group <- g
      grp_args[[length(grp_args) + 1L]] <- a
    }
  }

  stream_sums <- NULL
  stream_min <- stream_max <- NULL
  o_sums <- NULL

  on_chunk <- function(res) {
    if (is.null(stream_sums)) {
      stream_sums <<- res$sums
      stream_min <<- res$min
      stream_max <<- res$max
    } else {
      stream_sums <<- stream_sums + res$sums
      stream_min <<- pmin(stream_min, res$min, na.rm = TRUE)
      stream_max <<- pmax(stream_max, res$max, na.rm = TRUE)
    }
  }
  on_group <- function(res) {
    tg <- targets$link_id[targets$unn_group == res$unn_group]
    ti <- match(tg, targets$link_id)
    pg <- pairs[pairs$i %in% ti, ]
    Pg <- Matrix::sparseMatrix(
      i = match(pg$i, ti),
      j = match(pg$j, res$keep_sub),
      x = 1,
      dims = c(length(ti), length(res$keep_sub))
    )
    tsum <- as.matrix(Pg %*% res$sums[, colnames(res$sums) != "n_cells", drop = FALSE])
    if (is.null(o_sums)) {
      o_sums <<- matrix(0, n_t, ncol(tsum), dimnames = list(NULL, colnames(tsum)))
    }
    o_sums[ti, ] <<- tsum
  }

  progressr::with_progress(enable = verbose, {
    p <- progressr::progressor(steps = length(chunk_args) + length(grp_args))
    add_p <- function(x) lapply(x, function(a) {
      a$progressor <- p
      a
    })

    .run_rolling(
      add_p(chunk_args),
      fun = .sums_worker,
      n_workers = n_cores,
      on_value = on_chunk,
      packages = c("terra", "ihydro")
    )

    if (length(grp_args) > 0L) {
      # the worker only knows its arguments; carry the group id through
      grp_fun <- carrier::crate(
        function(unn_group, ...) {
          out <- .sums_worker(...)
          out$unn_group <- unn_group
          out
        },
        .sums_worker = .sums_worker
      )
      .run_rolling(
        add_p(grp_args),
        fun = grp_fun,
        n_workers = n_cores,
        on_value = on_group,
        packages = c("terra", "ihydro")
      )
    }
  })

  # ── Sum over each target's upstream subbasins ─────────────────────────────
  tsums <- as.matrix(P %*% stream_sums)
  pool_ext <- function(m, fun) {
    out <- matrix(NA_real_, n_t, ncol(m), dimnames = list(NULL, colnames(m)))
    for (v in colnames(m)) {
      out[, v] <- .group_apply(m[pairs$j, v], pairs$i, n_t, function(x) {
        x <- x[!is.na(x)]
        if (length(x) == 0L) NA_real_ else fun(x)
      })
    }
    out
  }
  tmin <- pool_ext(stream_min, min)
  tmax <- pool_ext(stream_max, max)

  if (length(ws_O) > 0L) {
    if (is.null(o_sums)) {
      # no target has outlet-weighted cells: all such statistics are NA
      k0 <- .block_contrib(
        matrix(numeric(0), 0, length(c(numb, cat, ws_O)), dimnames = list(NULL, c(numb, cat, ws_O))),
        numb, cat, ws_O, shift, lumped = FALSE
      )
      o_sums <- matrix(
        0, n_t, ncol(k0) - 1L,
        dimnames = list(NULL, setdiff(colnames(k0), "n_cells"))
      )
    }
    tsums <- cbind(tsums, o_sums)
  }

  out <- .catchment_stats(
    sums = tsums,
    tmin = tmin,
    tmax = tmax,
    numb = numb,
    cat = cat,
    weighting_scheme = weighting_scheme,
    loi_numeric_stats = loi_numeric_stats,
    shift = shift
  )
  out <- tibble::add_column(out, link_id = targets$link_id, .before = 1)
  out
}
