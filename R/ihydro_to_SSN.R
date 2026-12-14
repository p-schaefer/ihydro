#' Convert an ihydro stream network to an SSN object
#'
#' Builds a spatial stream network (SSN) object from the stream lines of an
#' `ihydro` object with the 'SSNbler' workflow, ready for spatial stream
#' network models in 'SSN2' (e.g. [SSN2::ssn_lm()] with tail-up covariances).
#' Observed and prediction sites are placed at the downstream end (outlet) of
#' their stream link.
#'
#' @details
#' The steps follow the SSNbler workflow
#' (<https://pet221.github.io/SSNbler/articles/introduction.html>):
#' 1. **Edges.** `stream_lines` are joined to the link attributes
#'    (`stream_links_attr`) and to `area`, the upstream catchment area of each
#'    link (sum of `sbbsn_area` over its upstream subbasins). They are then
#'    converted with [SSNbler::lines_to_lsn()]. `snap_tolerance` and
#'    `topo_tolerance` are both `sqrt(cell size) / 8`, well below the length
#'    of a stream link.
#' 2. **Topology.** If [SSNbler::lines_to_lsn()] reports topology errors
#'    (`node_errors.gpkg`), the function tries once to repair them: it moves the
#'    end of the offending tributary onto the nearest line and splits that line
#'    there. It then rebuilds the network, and stops if any errors remain.
#' 3. **Upstream distance and additive function values of edges** with
#'    [SSNbler::updist_edges()] (`calc_length = TRUE`, giving `Length` and
#'    `upDist`) and [SSNbler::afv_edges()]. The influence column is `area`, so
#'    tail-up weights are proportional to catchment area (`areaPI`,
#'    `afvArea`).
#' 4. **Sites.** `obs` and `pred` are placed at their link outlets
#'    (`stream_links`) and moved onto the edge of their own link (by
#'    `link_id`), at least half a cell from either end of it (at most half the
#'    edge length). This adds the `rid`, `ratio` and `snapdist` columns of
#'    [SSNbler::sites_to_lsn()]. Then [SSNbler::updist_sites()] and
#'    [SSNbler::afv_sites()] add `upDist` and `afvArea`.
#' 5. **Assembly** with [SSNbler::ssn_assemble()] into `ssn_path`, imported as
#'    an `SSN` object and validated with [SSNbler::ssn_check()] (a warning is
#'    given if the object is not valid).
#'
#' The steps are equivalent to running the SSNbler functions in the order of
#' the SSNbler introduction (sites added before the edge upstream distances
#' and AFVs), except for the site placement. [SSNbler::sites_to_lsn()] snaps a
#' site to the nearest edge. A link outlet on a confluence is as close to the
#' sibling tributary as to its own link, so the site can land on the wrong
#' tributary. A site exactly on the end of an edge can also get a `ratio` a
#' rounding error below 0, which fails [SSNbler::ssn_check()]. Sites further
#' than half a cell from the ends of their link are placed as
#' [SSNbler::sites_to_lsn()] would place them. This is checked in
#' `tests/testthat/test-ihydro_to_ssn.R`.
#'
#' All intermediate files (`edges.gpkg`, `nodes.gpkg`, `obs.gpkg`,
#' `pred.gpkg`, ...) are written to `lsn_path`.
#'
#' @param ihydro_obj An `ihydro` object (from [process_hydrology()] or
#'   [generate_vectors()] followed by [trace_flowpaths()]).
#' @param obs Observed sites: a data frame with a `link_id` column (e.g. the
#'   output of [fasttrib_points()] joined to response data). All other columns
#'   are kept as site attributes. Sites are placed at their link's outlet. An
#'   `sf` point object is used as given (its own geometry is snapped to the
#'   network). `NULL` for none.
#' @param pred Prediction sites, in the same form as `obs` (e.g.
#'   [fasttrib_points()] for all links). Stored in the SSN object as the
#'   prediction set `"pred"`. `NULL` for none.
#' @param lsn_path Directory for the SSNbler landscape network files. It is
#'   created if it does not exist. Defaults to a new temporary directory.
#' @param ssn_path Path of the `.ssn` directory to write. Defaults to
#'   `file.path(lsn_path, "ihydro.ssn")`. Overwritten if it exists.
#' @param verbose Logical. If `TRUE`, progress messages are printed, also by
#'   the SSNbler functions. Default `FALSE`.
#'
#' @return An `SSN` object (see [SSN2::ssn_import()]) with
#' - `edges`: the stream lines with the ihydro link attributes, `rid`,
#'   `Length`, `upDist`, `area`, `areaPI` and `afvArea`;
#' - `obs`: the observed sites (if `obs` was given), with `upDist` and
#'   `afvArea`;
#' - `preds$pred`: the prediction sites (if `pred` was given);
#' - `path`: `ssn_path`.
#'
#' @seealso [SSN2::ssn_create_distmat()], [SSN2::ssn_lm()] and
#'   [SSN2::ssn_glm()] for the models, and `vignette("ssn")`.
#'
#' @examples
#' \dontrun{
#' library(ihydro)
#' library(SSN2)
#'
#' # hydrology with sampling points, and attributes for every link
#' sites <- ex_data("sites_nc.shp")
#' sites_fp <- file.path(tempdir(), "sites.shp")
#' terra::writeVector(sites, sites_fp, overwrite = TRUE)
#'
#' hy <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   points = sites_fp,
#'   site_id_col = "site_id",
#'   snap_distance = 250L,
#'   break_on_noSnap = FALSE,
#'   output_filename = file.path(tempdir(), "hydro.gpkg"),
#'   return_products = FALSE
#' )
#' lc_fp <- file.path(tempdir(), "LC.tif")
#' terra::writeRaster(ex_data("landuse_r.tif"), lc_fp, overwrite = TRUE)
#' loi <- process_loi(input = hy, cat_inputs = list(landcover = lc_fp))
#' attr <- fasttrib_points(hy, weighting_scheme = c("lumped", "HAiFLO"))
#'
#' # observed sites: links with a sampling point and a response
#' resp <- sf::st_drop_geometry(sf::read_sf(sites_fp))
#' resp$site_id <- as.character(resp$site_id)
#' obs <- merge(attr[!is.na(attr$site_id), ], resp[, c("site_id", "value")])
#' # prediction sites: all other links
#' pred <- attr[is.na(attr$site_id), ]
#'
#' ssn <- ihydro_to_ssn(hy, obs = obs, pred = pred)
#'
#' ssn_create_distmat(ssn, predpts = "pred", overwrite = TRUE)
#' mod <- ssn_lm(
#'   value ~ LC_5_HAiFLO_prop,
#'   ssn.object = ssn,
#'   tailup_type = "exponential",
#'   euclid_type = "exponential",
#'   additive = "afvArea"
#' )
#' summary(mod)
#' predict(mod, newdata = "pred")
#' }
#'
#' @export
ihydro_to_ssn <- function(
    ihydro_obj,
    obs = NULL,
    pred = NULL,
    lsn_path = NULL,
    ssn_path = NULL,
    verbose = FALSE
) {
  rlang::check_installed("SSNbler", reason = "to use `ihydro_to_ssn()`.")
  .check_ihydro(ihydro_obj)

  n_cores <- .n_workers()
  site_list <- .prep_sites(ihydro_obj, obs, pred)
  site_list <- site_list[!vapply(site_list, is.null, logical(1))]

  if (is.null(lsn_path)) {
    lsn_path <- tempfile("ihydro_lsn_")
  }
  dir.create(lsn_path, showWarnings = FALSE, recursive = TRUE)
  if (is.null(ssn_path)) {
    ssn_path <- file.path(lsn_path, "ihydro.ssn")
  }

  edges <- .prep_edges(
    ihydro_obj,
    n_cores = n_cores,
    lsn_path = lsn_path,
    verbose = verbose
  )

  res <- terra::res(read_ihydro(ihydro_obj, "dem_final"))[[1]]
  for (nm in names(site_list)) {
    .say(verbose, "Placing {nm} sites on their stream links")
    site_list[[nm]] <- .place_sites(
      sites = site_list[[nm]],
      edges = edges,
      offset = res / 2
    )
    sf::write_sf(
      site_list[[nm]],
      file.path(lsn_path, paste0(nm, ".gpkg")),
      delete_dsn = TRUE,
      quiet = TRUE
    )
  }

  if (length(site_list) > 0L) {
    site_list <- SSNbler::updist_sites(
      sites = site_list,
      edges = edges,
      length_col = "Length",
      save_local = TRUE,
      lsn_path = lsn_path
    )

    site_list <- SSNbler::afv_sites(
      sites = site_list,
      edges = edges,
      afv_col = "afvArea",
      save_local = TRUE,
      lsn_path = lsn_path
    )
  }

  preds <- site_list[names(site_list) != "obs"]

  # Assemble SSN object (checked below: ssn_assemble() only checks when verbose)
  ssn_obj <- SSNbler::ssn_assemble(
    edges = edges,
    lsn_path = lsn_path,
    obs_sites = site_list$obs,
    preds_list = if (length(preds) > 0L) preds else NULL,
    ssn_path = ssn_path,
    import = TRUE,
    check = FALSE,
    afv_col = "afvArea",
    overwrite = TRUE,
    verbose = verbose
  )

  valid <- SSNbler::ssn_check(
    ssn_obj,
    check_obs = !is.null(site_list$obs),
    afv_col = "afvArea",
    verbose = FALSE
  )
  if (!isTRUE(valid)) {
    cli::cli_warn(c(
      "The assembled SSN object is not valid.",
      "i" = "Run {.code SSNbler::ssn_check(ssn, verbose = TRUE)} for details."
    ))
  }

  return(ssn_obj)
}


#' Convert iHydro stream data to lsn format
#' @param ihydro_obj An iHydro object
#' @param n_cores Number of cores to use for parallel processing
#' @param lsn_path Directory to save intermediate files
#' @param verbose Whether to print progress messages
#' @return A sf object of edges in lsn format
#' @noRd
.prep_edges <- function(
    ihydro_obj,
    n_cores = 1L,
    lsn_path = NULL,
    verbose = FALSE
) {
  .check_ihydro(ihydro_obj)

  stream_points <- .prep_ihydro_points(ihydro_obj)

  lns <- dplyr::mutate(
    read_ihydro(ihydro_obj, "stream_lines"),
    link_id = as.character(link_id)
  )
  lns <- dplyr::left_join(
    lns,
    stream_points,
    by = "link_id"
  )

  res <- terra::res(
    read_ihydro(ihydro_obj, "dem_final")
  )

  edges <- SSNbler::lines_to_lsn(
    streams = lns,
    lsn_path = lsn_path,
    check_topology = TRUE,
    snap_tolerance = sqrt(res[[1]])/8,
    topo_tolerance = sqrt(res[[1]])/8,
    overwrite = TRUE,
    use_parallel = n_cores > 1,
    no_cores = n_cores,
    verbose = verbose
  )

  err_fl <- file.path(lsn_path, "node_errors.gpkg")
  if (file.exists(err_fl)) {
    .say(verbose, "Attempting to fix topology errors")

    ers <- sf::read_sf(err_fl)

    ft <- file.remove(err_fl)

    ers_buff <- sf::st_buffer(ers, res[[1]] / 4)
    ers_lns <- suppressWarnings(sf::st_intersection(lns, ers_buff))
    ers_buff <- suppressWarnings(sf::st_cast(ers_buff, "LINESTRING"))
    ers_pnt <- suppressWarnings(sf::st_intersection(lns, ers_buff))

    parent_segs <- ers_pnt |>
      dplyr::group_by(pointid) |>
      tidyr::nest() |>
      dplyr::mutate(
        min_dist = purrr::map(
          data,
          ~ {
            dmat <- sf::st_distance(.x)
            dmat <- as.data.frame(as.table(dmat))
            dmat$Freq <- as.numeric(dmat$Freq)
            dmat <- dmat[dmat$Freq != 0, ]
            dmat <- dmat[which.min(dmat$Freq), ]
            out <- .x[as.numeric(as.character(c(dmat$Var1, dmat$Var2))), ]
            link_to_move <- out$link_id[rank(out$USChnLn_Fr)][1]
            coord_to_move_to <- sf::st_coordinates(
              out$geom[rank(out$USChnLn_Fr)][2]
            )
            list(
              link_to_move = link_to_move,
              coord_to_move_to = coord_to_move_to,
              link_to_recieve = out$link_id[rank(out$USChnLn_Fr)][2]
            )
          }
        )
      )

    for (i in parent_segs$min_dist) {
      trib_to_move <- lns[lns$link_id == i[[1]], ]
      coords <- sf::st_coordinates(trib_to_move)
      coords[nrow(coords), 1:2] <- unlist(i[[2]])
      coords <- sf::st_linestring(coords[, 1:2])
      lns$geom[lns$link_id == i[[1]]] <- coords

      parent_split <- tibble::as_tibble(lns[lns$link_id %in% i[[3]], ])
      parent_line <- sf::st_coordinates(parent_split$geom)[, 1:2]
      parent_line <- sf::st_linestring(parent_line)
      snap_point <- sf::st_point(i[[2]])
      parent_line <- sf::st_snap(parent_line, snap_point, sqrt(res[[1]])/16)
      parent_line <- sf::st_coordinates(parent_line)[, 1:2]

      parent_index <- apply(parent_line, 1, function(x) all(x == i[[2]]))
      parent_index <- which(parent_index)
      parent_line <- list(
        parent_line[1:parent_index, 1:2],
        parent_line[parent_index:nrow(parent_line), 1:2]
      )

      parent_line <- lapply(parent_line, sf::st_linestring)
      parent_line <- tibble::tibble(geom = sf::st_as_sfc(parent_line))

      parent_split <- dplyr::select(parent_split, -geom)
      parent_split <- dplyr::bind_rows(parent_split, parent_split)
      parent_split <- dplyr::bind_cols(
        parent_split,
        parent_line
      ) |>
        sf::st_as_sf()

      sf::st_crs(parent_split) <- sf::st_crs(lns)
      lns <- lns[!lns$link_id %in% i[[3]], ]
      lns <- dplyr::bind_rows(lns, parent_split)
    }

    #lns_inter <- sf::st_snap(lns, sf::st_union(lns), sqrt(res[[1]])/16)

    # Edges
    edges <- SSNbler::lines_to_lsn(
      streams = lns,
      lsn_path = lsn_path,
      check_topology = TRUE,
      snap_tolerance = sqrt(res[[1]])/8,
      topo_tolerance = sqrt(res[[1]])/8,
      overwrite = TRUE,
      use_parallel = n_cores > 1,
      no_cores = n_cores,
      verbose = verbose
    )

    if (file.exists(err_fl)) {
      ers2 <- sf::read_sf(err_fl)
      ers2 <- tibble::as_tibble(ers2)

      if (nrow(ers2) > 0) {
        rlang::abort(
          message = "The following topology errors could not be resolved:",
          body = c(ers2 |> capture.output())
        )
      }
    }
  }

  edges <- SSNbler::updist_edges(
    edges = edges,
    save_local = TRUE,
    lsn_path = lsn_path,
    calc_length = TRUE,
    verbose = verbose
  )

  edges <- SSNbler::afv_edges(
    edges = edges,
    infl_col = "area",
    segpi_col = "areaPI",
    afv_col = "afvArea",
    lsn_path = lsn_path
  )

  return(edges)

}

#' Prepare site data for conversion to lsn format
#' @param ihydro_obj An iHydro object
#' @param obs A data frame of observed site data with a link_id column
#' @param pred A data frame of predicted site data with a link_id column
#' @return A list of data frames for observed and predicted sites, with stream link attributes joined
#' @noRd
.prep_sites <- function(
    ihydro_obj,
    obs = NULL,
    pred = NULL
) {
  site_list <- list(
    obs = obs,
    pred = pred
  )
  if (is.null(obs) & is.null(pred)) {
    return(site_list)
  }

  sites <- read_ihydro(ihydro_obj, "stream_links")

  if (!is.null(obs)) {
    if (!"link_id" %in% colnames(obs)) {
      cli::cli_abort("{.arg obs} must contain a {.code link_id} column")
    }
    if (any(!obs$link_id %in% sites$link_id)) {
      missing_links <- obs$link_id[!obs$link_id %in% sites$link_id]
      cli::cli_abort(c(
        "{.arg obs} contains {.code link_id}s that are not in the iHydro object:",
        "x" = "{.code link_id}s: {.val {missing_links}}"
      ))
    }

    if (!inherits(obs, "sf")) {
      #cli::cli_abort("{.arg obs} must not be a class {.cls sf}")
      if (!inherits(obs, "data.frame")) {
        cli::cli_abort("{.arg obs} must be a {.cls data.frame}")
      }

      obs$link_id <- as.character(obs$link_id)

      site_list$obs <- dplyr::right_join(
        sites,
        obs,
        by = "link_id"
      )
    }
  }

  if (!is.null(pred)) {
    if (!"link_id" %in% colnames(pred)) {
      cli::cli_abort("{.arg pred} must contain a {.code link_id} column")
    }
    if (any(!pred$link_id %in% sites$link_id)) {
      missing_links <- pred$link_id[!pred$link_id %in% sites$link_id]
      cli::cli_abort(c(
        "{.arg pred} contains {.code link_id}s that are not in the iHydro object:",
        "x" = "{.code link_id}s: {.val {missing_links}}"
      ))
    }

    if (!inherits(pred, "sf")) {
      #cli::cli_abort("{.arg obs} must not be a class {.cls sf}")
      if (!inherits(pred, "data.frame")) {
        cli::cli_abort("{.arg pred} must be a {.cls data.frame}")
      }

      pred$link_id <- as.character(pred$link_id)

      site_list$pred <- dplyr::right_join(
        sites,
        pred,
        by = "link_id"
      )
    }

  }

  return(site_list)
}

#' Place sites on the edge of their own stream link
#'
#' Replaces [SSNbler::sites_to_lsn()]. That function snaps each site to the
#' nearest edge, and ihydro sites sit at link outlets: an outlet on a
#' confluence node is as close to the sibling tributary as to its own link,
#' so the site can land on the wrong edge, and a site exactly on an edge end
#' can get a ratio a rounding error outside `[0, 1]` (which fails
#' [SSNbler::ssn_check()]). Here each site goes to the edge of its `link_id`
#' (the nearest one if the topology repair split that link), at its projected
#' position, kept at least `offset` from either end of the edge (at most half
#' the edge length).
#'
#' @param sites An `sf` point object with a `link_id` column.
#' @param edges The lsn edges, with `rid`, `link_id` and `Length`.
#' @param offset Minimum distance of a site from either end of its edge, in
#'   map units.
#' @return `sites`, moved onto their edges, with the `rid`, `ratio` and
#'   `snapdist` columns of [SSNbler::sites_to_lsn()]. `ratio` is the distance
#'   from the downstream end of the edge as a fraction of its length.
#' @noRd
.place_sites <- function(sites, edges, offset) {
  sites <- sites[, setdiff(names(sites), c("rid", "ratio", "snapdist", "fid"))]
  sites$link_id <- as.character(sites$link_id)
  edge_link <- as.character(edges$link_id)
  edge_geom <- sf::st_geometry(edges)
  site_geom <- sf::st_geometry(sites)

  idx <- match(sites$link_id, edge_link)
  if (anyNA(idx)) {
    missing_links <- unique(sites$link_id[is.na(idx)])
    cli::cli_abort(c(
      "Some sites are on links that have no stream line:",
      "x" = "{.code link_id}s: {.val {missing_links}}"
    ))
  }
  # links split by the topology repair: the nearest of their pieces
  split_links <- unique(edge_link[duplicated(edge_link)])
  for (i in which(sites$link_id %in% split_links)) {
    cand <- which(edge_link == sites$link_id[i])
    idx[i] <- cand[which.min(sf::st_distance(site_geom[i], edge_geom[cand]))]
  }

  line <- edge_geom[idx]
  len <- edges$Length[idx]
  # edges run downstream, so the distance from the start is measured from the
  # upstream end
  from_us <- sf::st_line_project(line, site_geom)
  off <- pmin(offset, len / 2)
  from_ds <- pmin(pmax(len - from_us, off), len - off)

  new_geom <- sf::st_line_interpolate(line, len - from_ds)

  sites$rid <- edges$rid[idx]
  sites$ratio <- from_ds / len
  sites$snapdist <- as.numeric(
    sf::st_distance(site_geom, new_geom, by_element = TRUE)
  )
  sf::st_geometry(sites) <- new_geom
  sites
}

#' Prepare stream points for conversion to lsn format
#' @param ihydro_obj An iHydro object
#' @param keep_site_id_col Whether to keep the site ID column in the output
#' @param keep_dir_cols Whether to keep the directional columns (e.g. ustrib_, uslink_, dstrib_, dslink_) in the output
#' @return A data frame of stream points with attributes joined from the iHydro object
#' @noRd
.prep_ihydro_points <- function(
    ihydro_obj,
    keep_site_id_col = TRUE,
    keep_dir_cols = TRUE
) {
  site_id_col <- read_ihydro(ihydro_obj, "site_id_col")[[1]]

  sites <- read_ihydro(ihydro_obj, "stream_links_attr") |>
    dplyr::filter(link_lngth > 0)

  subb_lookup <- ihydro::read_ihydro(
    ihydro_obj,
    "us_flowpaths"
  )

  stream_points <- dplyr::left_join(
    subb_lookup,
    sites,
    by = c("origin_link_id" = "link_id")
  ) |>
    dplyr::group_by(pour_point_id) |>
    dplyr::summarise(
      area = sum(sbbsn_area, na.rm = TRUE)
    )

  stream_points <- dplyr::rename(
    stream_points,
    link_id = pour_point_id
  )

  stream_points <- dplyr::left_join(
    stream_points,
    sites,
    by = "link_id"
  )

  stream_points <- dplyr::select(
    stream_points,
    link_id,
    tidyselect::any_of(site_id_col),
    tidyselect::everything(),
    -ID,
    -link_type,
    -link_class,
  )

  if (!keep_site_id_col) {
    stream_points <- dplyr::select(
      stream_points,
      -tidyselect::any_of(site_id_col)
    )
  }

  if (!keep_dir_cols) {
    stream_points <- dplyr::select(
      stream_points,
      -tidyselect::starts_with(c("ustrib_", "uslink_", "dstrib_", "dslink_"))
    )
  }

  return(stream_points)
}
