#' Check mapped streams for problems
#'
#' Looks for the defects of a mapped stream layer that matter when it is used
#' to build a stream network: ends that do not quite meet, lines that cross or
#' touch without a shared end, loops (braided channels), separate parts, and
#' lines digitized against the direction of the others. Nothing is changed;
#' the result says what was found and where.
#'
#' @details
#' Multi-part features are split into single lines first, and empty and
#' zero-length lines are dropped. Two lines are connected when they share an
#' end point exactly. The checks:
#' - **Gaps**: an end that touches no other line, but lies within `tolerance`
#'   of one. Lines that meet the line's other end are not counted, so a short
#'   headwater line is not a gap.
#' - **Missing nodes**: an end that lies on another line between that line's
#'   ends, so the other line is not split at the junction.
#' - **Crossings**: two lines that cross where neither ends.
#' - **Duplicates**: lines with the same geometry as an earlier line.
#' - **Loops**: lines that are part of a closed loop, as in a braided channel
#'   or around an island. A D8 flow direction cannot follow both sides of a
#'   loop.
#' - **Parts**: groups of lines that are not connected to the others, counted
#'   as the lines are, and again with gaps and missing nodes treated as
#'   connections.
#' - **Direction**: whether the lines are digitized downstream (from source to
#'   mouth) or upstream, and which lines run against the others. The outlet of
#'   each part is taken to be the node that the fewest lines point away from.
#'   With `dem`, the elevations at the ends of the lines decide whether the
#'   layer as a whole is digitized downstream or upstream; without it, the
#'   direction that most lines agree with is used. Lines in loops are not
#'   assessed.
#'
#' Stream burning in [process_flowdir()] only uses where the lines are, so it
#' tolerates all of these. They matter for anything that follows the lines
#' from end to end.
#'
#' @param streams Mapped streams: a file path, or an `sf`, `SpatVector` or
#'   `PackedSpatVector` of lines, in a projected CRS.
#' @param dem Optional DEM (a file path, or a `SpatRaster` or
#'   `PackedSpatRaster`). If given, the streams are projected to its CRS and
#'   clipped to its extent, as [process_flowdir()] does, and its elevations
#'   are used in the direction check.
#' @param tolerance Numeric. Distance, in map units, within which an end
#'   counts as nearly touching another line. Default: one cell of `dem`.
#'   Needed when `dem` is not given.
#'
#' @return A list of class `ihydro_stream_check`, with a `print()` method:
#' - `summary`: a data frame with one row per check (`check`, `n`, `detail`);
#' - `lines`: an `sf` of the single lines, with `feature` (row of `streams`),
#'   `line_id`, `length`, `part` (connected part, with gaps and missing nodes
#'   treated as connections), `in_loop`, and `reversed` (`NA` where not
#'   assessed);
#' - `issues`: an `sf` of points, one per gap, missing node and crossing, with
#'   `issue`, `line_id`, `other_line_id` and `distance`;
#' - `ends`: an `sf` of points, one per line end that touches no other end,
#'   with `line_id`, `type` (`"free"`, `"gap"` or `"no_node"`) and `role`
#'   (`"head"` or `"outlet"`; `NA` unless `type` is `"free"`);
#' - `tolerance`.
#'
#' @seealso [assess_streams()] to compare a derived stream network with the
#'   mapped streams.
#'
#' @examples
#' # The south-west quarter of the example data
#' dem <- ex_data("elev_ned_30m.tif")
#' e <- terra::ext(dem)
#' quarter <- terra::ext(
#'   e$xmin, (e$xmin + e$xmax) / 2,
#'   e$ymin, (e$ymin + e$ymax) / 2
#' )
#' checked <- check_streams(
#'   streams = terra::crop(ex_data("streams.shp"), quarter),
#'   dem = terra::crop(dem, quarter)
#' )
#' checked
#'
#' # Where the problems are
#' plot(sf::st_geometry(checked$lines), col = "grey50")
#' plot(checked$issues["issue"], add = TRUE, pch = 19)
#'
#' @export
check_streams <- function(streams, dem = NULL, tolerance = NULL) {
  temp_dir <- .ensure_temp_dir(NULL)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)

  if (!is.null(dem)) {
    dem <- .process_input(dem, working_dir = temp_dir)
    if (!inherits(dem, "SpatRaster")) {
      cli::cli_abort("{.arg dem} must resolve to a {.cls SpatRaster}.")
    }
    dem <- dem[[1]]
  }
  lines <- .read_stream_lines(streams, grid = dem, temp_dir = temp_dir)

  if (is.null(tolerance)) {
    if (is.null(dem)) {
      cli::cli_abort("{.arg tolerance} is needed when {.arg dem} is not given.")
    }
    tolerance <- max(terra::res(dem))
  }
  if (!is.numeric(tolerance) || length(tolerance) != 1L || is.na(tolerance) || tolerance < 0) {
    cli::cli_abort("{.arg tolerance} must be a single number >= 0.")
  }

  topo <- .stream_topology(lines, tolerance = tolerance, dem = dem)
  crs <- sf::st_crs(lines)

  lines$part <- topo$part
  lines$in_loop <- topo$in_loop
  lines$reversed <- topo$reversed

  n_lines <- nrow(lines)
  n_multipart <- sum(table(lines$feature) > 1L)
  n_dropped <- attr(lines, "n_dropped")
  count <- function(issue) sum(topo$issues$issue == issue)
  summary <- data.frame(
    check = c(
      "lines",
      "multipart",
      "dropped",
      "gaps",
      "missing_nodes",
      "crossings",
      "duplicates",
      "loops",
      "parts",
      "parts_snapped",
      "reversed",
      "direction"
    ),
    n = c(
      n_lines,
      n_multipart,
      n_dropped,
      count("gap"),
      count("no_node"),
      count("crossing"),
      sum(topo$duplicate),
      topo$n_loops,
      topo$n_parts_exact,
      topo$n_parts,
      sum(topo$reversed, na.rm = TRUE),
      NA
    ),
    detail = c(
      "single lines checked",
      "features with more than one part",
      "empty or zero-length lines dropped",
      "ends within the tolerance of another line, not touching it",
      "ends on another line, between its ends",
      "places where two lines cross and neither ends",
      "lines with the geometry of an earlier line",
      paste0("closed loops (", sum(topo$in_loop), " lines in loops)"),
      "connected parts, as the lines are",
      "connected parts, with gaps and missing nodes joined",
      "lines digitized against the others",
      paste("lines are digitized", topo$direction)
    )
  )

  structure(
    list(
      summary = summary,
      lines = lines,
      issues = .points_sf(topo$issues, crs),
      ends = .points_sf(topo$ends, crs),
      tolerance = tolerance
    ),
    class = "ihydro_stream_check"
  )
}

#' @export
print.ihydro_stream_check <- function(x, ...) {
  s <- stats::setNames(x$summary$n, x$summary$check)
  n_lines <- s[["lines"]]
  total_length <- format(round(sum(x$lines$length)), big.mark = ",")
  direction <- sub(".* ", "", x$summary$detail[x$summary$check == "direction"])
  cli::cli_text(
    "{.strong Mapped streams}: {n_lines} line{?s}, {total_length} map units, digitized {direction}"
  )
  cli::cli_text("Tolerance: {signif(x$tolerance, 4)} map units")
  report <- function(check, found, clean) {
    n <- s[[check]]
    if (n > 0) {
      cli::cli_alert_warning(found, .envir = environment())
    } else {
      cli::cli_alert_success(clean)
    }
  }
  report("gaps", "{n} end{?s} nearly touch{?es/} another line (gap{?s})", "No gaps")
  report(
    "missing_nodes",
    "{n} end{?s} lie{?s/} on another line that is not split there",
    "No missing nodes"
  )
  report("crossings", "{n} crossing{?s} without a shared end", "No crossings")
  report("duplicates", "{n} duplicate line{?s}", "No duplicate lines")
  n_loop_lines <- sum(x$lines$in_loop)
  report("loops", "{n} loop{?s} ({n_loop_lines} line{?s} in loops)", "No loops")
  report("reversed", "{n} line{?s} digitized against the others", "No reversed lines")
  if (s[["parts_snapped"]] > 1) {
    cli::cli_alert_info(
      "{s[['parts_snapped']]} separate parts ({s[['parts']]} before gaps and missing nodes are joined)"
    )
  } else if (s[["parts"]] > 1) {
    cli::cli_alert_info("One network once gaps and missing nodes are joined ({s[['parts']]} parts as the lines are)")
  } else {
    cli::cli_alert_success("One connected network")
  }
  if (s[["multipart"]] > 0 || s[["dropped"]] > 0) {
    cli::cli_alert_info(
      "{s[['multipart']]} multi-part feature{?s} split; {s[['dropped']]} empty or zero-length line{?s} dropped"
    )
  }
  invisible(x)
}


# ── Reading the mapped streams ───────────────────────────────────────────────

#' Read mapped streams as single lines
#'
#' @param streams File path or spatial object of lines.
#' @param grid `SpatRaster` to project and clip the lines to, or `NULL` to
#'   leave them where they are.
#' @param temp_dir Directory for temporary files.
#' @return `sf` of `LINESTRING`s with `feature` (row of `streams`), `line_id`
#'   and `length`. The number of empty and zero-length lines that were dropped
#'   is in `attr(, "n_dropped")`.
#' @noRd
.read_stream_lines <- function(streams, grid = NULL, temp_dir = NULL, arg = "streams") {
  lines <- .process_input(streams, working_dir = temp_dir)
  if (!inherits(lines, "SpatVector") || !terra::is.lines(lines)) {
    cli::cli_abort("{.arg {arg}} must be lines.")
  }
  lines <- lines[, 0]
  lines$feature <- seq_len(nrow(lines))
  if (!is.null(grid)) {
    grid_crs <- terra::crs(grid)
    lines <- .process_input(
      lines,
      align_to = .crs_template(grid_crs, lines = TRUE),
      clip_region = terra::as.polygons(terra::ext(grid), crs = grid_crs),
      working_dir = temp_dir
    )
  }
  lines <- sf::st_zm(sf::st_as_sf(lines))
  if (isTRUE(sf::st_is_longlat(lines))) {
    cli::cli_abort("{.arg {arg}} must have a projected CRS.")
  }

  n_given <- nrow(lines)
  lines <- lines[!sf::st_is_empty(lines), ]
  n_empty <- n_given - nrow(lines)
  lines <- suppressWarnings(
    sf::st_cast(sf::st_cast(lines, "MULTILINESTRING"), "LINESTRING")
  )
  lines$length <- as.numeric(sf::st_length(lines))
  n_zero <- sum(lines$length == 0)
  lines <- lines[lines$length > 0, ]
  if (nrow(lines) == 0L) {
    cli::cli_abort("{.arg {arg}} has no lines{if (!is.null(grid)) ' inside the DEM'}.")
  }
  lines$line_id <- seq_len(nrow(lines))
  lines <- lines[, c("feature", "line_id", "length")]
  rownames(lines) <- NULL
  attr(lines, "n_dropped") <- n_empty + n_zero
  lines
}

#' An `sf` of points from a data frame with `x` and `y`
#' @noRd
.points_sf <- function(x, crs) {
  geometry <- if (nrow(x) == 0L) {
    sf::st_sfc(crs = crs)
  } else {
    sf::st_as_sfc(sf::st_as_sf(x[, c("x", "y")], coords = c("x", "y"), crs = crs))
  }
  sf::st_sf(x[, setdiff(names(x), c("x", "y")), drop = FALSE], geometry = geometry)
}


# ── Topology of the mapped streams ───────────────────────────────────────────

#' Nodes, connections and defects of a set of stream lines
#'
#' Lines are connected where their end points are equal. See
#' [check_streams()] for the checks.
#'
#' @param lines `sf` of `LINESTRING`s (from `.read_stream_lines()`).
#' @param tolerance Distance within which an end nearly touches another line.
#' @param dem `SpatRaster` of elevations, or `NULL`.
#' @return A list. One value per line in `part`, `in_loop`, `reversed` and
#'   `duplicate`; the data frames `issues` and `ends` (with `x` and `y`);
#'   `n_loops`, `n_parts_exact`, `n_parts` and `direction` (`"downstream"` or
#'   `"upstream"`).
#' @noRd
.stream_topology <- function(lines, tolerance, dem = NULL) {
  geom <- sf::st_geometry(lines)
  n <- length(geom)

  # ── Nodes: the distinct end points ───────────────────────────────────────
  coords <- sf::st_coordinates(geom)
  of_line <- coords[, "L1"]
  start_xy <- coords[!duplicated(of_line), c("X", "Y"), drop = FALSE]
  end_xy <- coords[!duplicated(of_line, fromLast = TRUE), c("X", "Y"), drop = FALSE]
  xy <- rbind(start_xy, end_xy)
  key <- paste(xy[, 1], xy[, 2])
  node <- match(key, unique(key))
  node_xy <- xy[!duplicated(key), , drop = FALSE]
  n_nodes <- nrow(node_xy)
  from <- node[seq_len(n)]
  to <- node[n + seq_len(n)]
  degree <- tabulate(c(from, to), n_nodes)

  # ── Ends that touch no other end: free, or nearly touching a line ────────
  dangle_node <- which(degree == 1L)
  at <- match(dangle_node, c(from, to))
  dangle_line <- (at - 1L) %% n + 1L
  ends <- data.frame(
    line_id = lines$line_id[dangle_line],
    type = rep("free", length(dangle_node)),
    role = NA_character_,
    x = node_xy[dangle_node, 1],
    y = node_xy[dangle_node, 2]
  )
  near <- .nearest_other_line(
    xy = node_xy[dangle_node, , drop = FALSE],
    own_line = dangle_line,
    geom = geom,
    from = from,
    to = to,
    tolerance = tolerance
  )
  touches <- !is.na(near$line) & near$distance <= tolerance * 1e-6
  nearly <- !is.na(near$line) & !touches
  ends$type[touches] <- "no_node"
  ends$type[nearly] <- "gap"

  joined <- which(touches | nearly)
  issues <- data.frame(
    issue = ends$type[joined],
    line_id = ends$line_id[joined],
    other_line_id = lines$line_id[near$line[joined]],
    distance = near$distance[joined],
    x = ends$x[joined],
    y = ends$y[joined]
  )

  # ── Crossings and duplicates ─────────────────────────────────────────────
  issues <- rbind(issues, .line_crossings(geom, lines$line_id))
  same <- sf::st_equals(geom)
  duplicate <- vapply(seq_len(n), function(i) any(same[[i]] < i), logical(1))

  # ── Loops and connected parts ────────────────────────────────────────────
  graph <- igraph::make_graph(as.vector(rbind(from, to)), n = n_nodes, directed = FALSE)
  exact <- igraph::components(graph)
  in_loop <- !seq_len(n) %in% as.integer(igraph::bridges(graph))
  n_loops <- n - n_nodes + exact$no

  # a gap or a missing node joins the end to the nearer end of the other line
  other <- near$line[joined]
  end_node <- dangle_node[joined]
  to_from <- sqrt(rowSums((node_xy[end_node, , drop = FALSE] - node_xy[from[other], , drop = FALSE])^2))
  to_to <- sqrt(rowSums((node_xy[end_node, , drop = FALSE] - node_xy[to[other], , drop = FALSE])^2))
  joined_to <- ifelse(to_from <= to_to, from[other], to[other])
  a <- c(from, end_node)
  b <- c(to, joined_to)
  is_line <- rep(c(TRUE, FALSE), c(n, length(end_node)))
  snapped <- igraph::components(
    igraph::make_graph(as.vector(rbind(a, b)), n = n_nodes, directed = FALSE)
  )
  part_of_node <- snapped$membership

  # ── Direction ────────────────────────────────────────────────────────────
  elevation <- if (is.null(dem)) NULL else terra::extract(dem, node_xy)[, 1]
  flow <- .stream_direction(
    a = a,
    b = b,
    is_line = is_line,
    part_of_node = part_of_node,
    downstream = .digitized_downstream(elevation[from], elevation[to]),
    elevation = elevation
  )
  level_from <- flow$level[from]
  level_to <- flow$level[to]
  reversed <- if (flow$downstream) level_to > level_from else level_to < level_from
  reversed[in_loop | level_from == level_to] <- NA

  is_free <- ends$type == "free"
  ends$role[is_free] <- ifelse(dangle_node[is_free] %in% flow$outlets, "outlet", "head")

  list(
    part = part_of_node[from],
    in_loop = in_loop,
    reversed = reversed,
    duplicate = duplicate,
    issues = issues,
    ends = ends,
    n_loops = n_loops,
    n_parts_exact = exact$no,
    n_parts = snapped$no,
    direction = if (flow$downstream) "downstream" else "upstream"
  )
}

#' The nearest line to each point, among the lines not connected to its own
#'
#' @param xy Matrix of points (line ends).
#' @param own_line Line of each point.
#' @param geom `sfc` of the lines; `from`, `to`: their end nodes.
#' @return `data.frame(line, distance)`: the nearest line within `tolerance`
#'   that shares no node with the point's own line, and the distance to it;
#'   `NA` where there is none.
#' @noRd
.nearest_other_line <- function(xy, own_line, geom, from, to, tolerance) {
  out <- data.frame(
    line = rep(NA_integer_, nrow(xy)),
    distance = rep(NA_real_, nrow(xy))
  )
  if (nrow(xy) == 0L) {
    return(out)
  }
  n <- length(geom)
  points <- sf::st_as_sfc(
    sf::st_as_sf(as.data.frame(xy), coords = 1:2, crs = sf::st_crs(geom))
  )
  # A slightly larger buffer finds the lines that may be within the tolerance
  # (with a spatial index, unlike st_is_within_distance()); the distances
  # computed below decide.
  within <- sf::st_intersects(sf::st_buffer(points, tolerance * 1.05), geom)
  lines_at <- split(rep(seq_len(n), 2), c(from, to))
  candidates <- lapply(seq_along(within), function(k) {
    own <- own_line[k]
    connected <- c(
      lines_at[[as.character(from[own])]],
      lines_at[[as.character(to[own])]]
    )
    setdiff(within[[k]], connected)
  })
  point <- rep(seq_along(candidates), lengths(candidates))
  line <- unlist(candidates, use.names = FALSE)
  if (length(line) == 0L) {
    return(out)
  }
  distance <- as.numeric(sf::st_distance(points[point], geom[line], by_element = TRUE))
  in_reach <- distance <= tolerance
  point <- point[in_reach]
  line <- line[in_reach]
  distance <- distance[in_reach]
  nearest <- order(point, distance)
  nearest <- nearest[!duplicated(point[nearest])]
  out$line[point[nearest]] <- line[nearest]
  out$distance[point[nearest]] <- distance[nearest]
  out
}

#' Points where two lines cross and neither ends
#' @noRd
.line_crossings <- function(geom, line_id) {
  crossing <- sf::st_crosses(geom)
  first <- rep(seq_along(crossing), lengths(crossing))
  second <- unlist(crossing, use.names = FALSE)
  once <- first < second
  first <- first[once]
  second <- second[once]
  found <- lapply(seq_along(first), function(k) {
    at <- sf::st_intersection(geom[first[k]], geom[second[k]])
    at <- sf::st_coordinates(suppressWarnings(sf::st_cast(at, "POINT")))
    if (nrow(at) == 0L) {
      return(NULL)
    }
    data.frame(
      issue = "crossing",
      line_id = line_id[first[k]],
      other_line_id = line_id[second[k]],
      distance = 0,
      x = at[, 1],
      y = at[, 2]
    )
  })
  found <- do.call(rbind, found)
  if (is.null(found)) {
    found <- data.frame(
      issue = character(0),
      line_id = integer(0),
      other_line_id = integer(0),
      distance = numeric(0),
      x = numeric(0),
      y = numeric(0)
    )
  }
  found
}

#' Whether the lines are digitized downstream, from the elevations at their ends
#'
#' @param start,end Elevation at the start and at the end of each line, or
#'   `NULL` without a DEM.
#' @return `TRUE` if more lines start higher than they end than the reverse,
#'   `FALSE` for the opposite, and `NA` without a DEM, or when it cannot tell.
#' @noRd
.digitized_downstream <- function(start, end) {
  if (is.null(start)) {
    return(NA)
  }
  falls <- sum(start > end, na.rm = TRUE)
  rises <- sum(start < end, na.rm = TRUE)
  if (falls == rises) NA else falls > rises
}

#' Outlets and flow direction of a stream network
#'
#' For every node, counts the lines that point away from it (those that would
#' have to be reversed for all lines to lead to it). The outlet of each part is
#' the node with the fewest (lines digitized downstream) or the most (lines
#' digitized upstream); among nodes with the same count, the lowest one when
#' elevations are given. The counts are made on a spanning tree of each part,
#' moving the root from each node to its neighbours.
#'
#' @param a,b End nodes of the edges: the lines, from start (`a`) to end
#'   (`b`), and the joins across gaps.
#' @param is_line Whether each edge is a line (a join has no direction).
#' @param part_of_node Connected part of each node.
#' @param downstream Whether the lines are digitized downstream, or `NA` to
#'   use the direction that needs the fewest lines reversed.
#' @param elevation Elevation of each node, or `NULL`.
#' @return `list(downstream, outlets, level)`: the direction used, the outlet
#'   node of each part, and the number of edges between each node and the
#'   outlet of its part.
#' @noRd
.stream_direction <- function(a, b, is_line, part_of_node, downstream = NA, elevation = NULL) {
  n_nodes <- length(part_of_node)
  root <- which(!duplicated(part_of_node))
  tree <- .bfs(n_nodes, a, b, roots = root)

  child <- which(!is.na(tree$parent))
  via <- tree$parent_edge[child]
  # the line from a child to its parent points towards the first root
  towards <- is_line[via] & a[via] == child
  away <- is_line[via] & a[via] != child

  n_away <- numeric(n_nodes)
  first_count <- tapply(away, factor(part_of_node[child], levels = seq_len(max(part_of_node))), sum)
  first_count[is.na(first_count)] <- 0
  n_away[root] <- first_count[part_of_node[root]]
  # with the root moved to the child, that one line counts the other way
  change <- numeric(n_nodes)
  change[child] <- towards - away
  for (nodes in split(child, tree$level[child])) {
    n_away[nodes] <- n_away[tree$parent[nodes]] + change[nodes]
  }

  n_tree_lines <- tapply(
    is_line[via],
    factor(part_of_node[child], levels = seq_len(max(part_of_node))),
    sum
  )
  n_tree_lines[is.na(n_tree_lines)] <- 0
  fewest <- tapply(n_away, part_of_node, min)
  most <- tapply(n_away, part_of_node, max)
  if (is.na(downstream)) {
    downstream <- sum(fewest) <= sum(n_tree_lines - most)
  }
  if (is.null(elevation)) {
    elevation <- rep(0, n_nodes)
  }
  elevation[is.na(elevation)] <- Inf
  outlets <- as.integer(tapply(seq_len(n_nodes), part_of_node, function(nodes) {
    counts <- if (downstream) n_away[nodes] else -n_away[nodes]
    nodes[order(counts, elevation[nodes])[1]]
  }))

  list(
    downstream = downstream,
    outlets = outlets,
    level = .bfs(n_nodes, a, b, roots = outlets)$level
  )
}

#' Breadth-first search from several roots at once
#'
#' @param n_nodes Number of nodes.
#' @param a,b End nodes of the (undirected) edges.
#' @param roots Nodes to start from.
#' @return `list(level, parent, parent_edge)`, one value per node: the number
#'   of edges to the nearest root (`NA` if none is reached), the node it was
#'   reached from, and the edge it was reached by (`NA` for the roots).
#' @noRd
.bfs <- function(n_nodes, a, b, roots) {
  src <- c(a, b)
  dst <- c(b, a)
  edge <- rep(seq_along(a), 2)
  by_src <- order(src)
  dst <- dst[by_src]
  edge <- edge[by_src]
  n_out <- tabulate(src, n_nodes)
  before <- cumsum(n_out) - n_out

  level <- rep(NA_integer_, n_nodes)
  parent <- rep(NA_integer_, n_nodes)
  parent_edge <- rep(NA_integer_, n_nodes)
  level[roots] <- 0L
  frontier <- roots
  depth <- 0L
  while (length(frontier) > 0L) {
    depth <- depth + 1L
    n_next <- n_out[frontier]
    i <- sequence(n_next, from = before[frontier] + 1L)
    reached <- dst[i]
    reached_from <- rep(frontier, n_next)
    reached_by <- edge[i]
    new <- is.na(level[reached])
    new[new] <- !duplicated(reached[new])
    frontier <- reached[new]
    level[frontier] <- depth
    parent[frontier] <- reached_from[new]
    parent_edge[frontier] <- reached_by[new]
  }
  list(level = level, parent = parent, parent_edge = parent_edge)
}
