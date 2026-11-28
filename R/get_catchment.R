#' Generate upstream catchment areas
#'
#' Retrieves complete upstream catchment polygons for specified reaches or
#' sampling points. Results are cached in the `Catchment_poly` layer.
#'
#' @param input An `ihydro` object.
#' @param sample_points Character vector of site IDs (must exist in the `site_id_col` column provided in [generate_vectors()]), or `NULL`.
#' @param link_id Character vector of link IDs, or `NULL`.
#' @param temp_dir Temporary file directory.
#' @param verbose Logical.
#' @param return Logical. If `FALSE`, the catchments are only computed and
#'   cached in `Catchment_poly`, and `NULL` is returned invisibly.
#'
#' @return An `sf` object of upstream catchments: one `MULTIPOLYGON` row per
#'   link, the exact union of the link's upstream subbasins.
#'
#' @export
#' @examples
#' \dontrun{
#' # Example usage
#' tdir <- tempdir()
#'
#' ex_dem <- ex_data("elev_ned_30m.tif")
#' ex_streams <- ex_data("streams.shp")
#' ex_points <- ex_data("sites_nc.shp")
#' output_gpkg <- file.path(tdir, "output.gpkg")
#'
#' ihydro_obj <- ihydro::process_hydrology(
#'    dem = ex_dem,
#'    threshold = 1000,
#'    burn_streams = ex_streams,
#'    burn_depth = 5,
#'    burn_slope_dist = 250,
#'    burn_slope_depth = 5,
#'    min_length = 3,
#'    depression_corr = "breach",
#'    points = ex_points,
#'    site_id_col = "site_id",
#'    snap_distance = 150,
#'    break_on_noSnap = FALSE,
#'    pwise_dist = TRUE,
#'    pwise_all_links = TRUE,
#'    output_filename = output_gpkg,
#'    return_products = TRUE,
#'    verbose = TRUE
#' )
#'
#' catch_poly <- ihydro::get_catchment(
#'   input = ihydro_obj,
#'   sample_points = c("101.1"),
#'   link_id = c("800"),
#' )
#'
#' mapview::mapview(catch_poly) +
#'   mapview::mapview(ihydro::read_ihydro(ihydro_obj, "streams"))
#'
#' }
#'

get_catchment <- function(
  input,
  sample_points = NULL,
  link_id = NULL,
  temp_dir = NULL,
  verbose = FALSE,
  return = TRUE
) {
  .check_ihydro(input)

  db_fp <- input$outfile
  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)

  ihydro_tbl <- ihydro_layers(input)

  # Catchments cached by ihydro <= 0.0.3 are round-buffered, hole-filled
  # POLYGONs; rebuild them as exact MULTIPOLYGONs.
  if ("Catchment_poly" %in% ihydro_tbl$layer_name &&
      !identical(.gpkg_geom_type(db_fp, "Catchment_poly"), "MULTIPOLYGON")) {
    cli::cli_inform(c(
      "i" = "Rebuilding the {.val Catchment_poly} cache: it was made by an older ihydro version."
    ))
    sf::st_delete(db_fp, layer = "Catchment_poly", quiet = TRUE)
    ihydro_tbl <- ihydro_layers(input)
  }
  .index_link_id(db_fp, c("Subbasins_poly", "Catchment_poly"))

  # Check for existing catchments (IDs only; no geometry is read)
  site_id_col <- .read_site_id_col(db_fp)
  existing_ids <- .cached_catchment_ids(db_fp, ihydro_tbl)

  # Resolve targets
  target_ids <- .target_id_fun(
    db_fp = db_fp,
    sample_points = sample_points,
    link_id = link_id
  )
  target_link_ids <- unique(as.character(target_ids$link_id))
  target_link_ids <- target_link_ids[!is.na(target_link_ids)]

  still_needed <- target_link_ids[!target_link_ids %in% existing_ids]
  n_cached <- length(target_link_ids) - length(still_needed)

  if (length(still_needed) > 0) {
    if (verbose) {
      cli::cli_alert_info(
        "Generating catchments for {.val {length(still_needed)}} targets ({.val {n_cached}} already cached)."
      )
    }

    # ── Order by cost (largest first) for load balancing ───────────────────
    # A catchment's cost grows with its number of upstream subbasins.
    still_needed <- .order_by_catchment_cost(db_fp, still_needed)

    # ── Compute in batches, appending each batch to the GeoPackage ─────────
    # so an interrupted run resumes where it stopped.
    n_workers <- as.integer(.n_workers())
    batch_size <- getOption(
      "ihydro.catchment_batch_size",
      max(200L, 50L * n_workers)
    )
    cost <- attr(still_needed, "cost")
    batch_idx <- ceiling(seq_along(still_needed) / batch_size)
    batches <- split(still_needed, batch_idx)
    batch_costs <- split(cost, batch_idx)

    progressr::with_progress(enable = verbose, {
      p <- progressr::progressor(steps = length(still_needed))

      for (b in seq_along(batches)) {
        # Within a batch, spread links over 2 bins per worker by cost
        # (largest first, each to the lightest bin); bins are dispatched
        # dynamically, so few futures are created but load stays balanced.
        bins <- .balance_bins(
          batches[[b]],
          batch_costs[[b]],
          n_bins = 2L * n_workers
        )
        catch <- furrr::future_map(
          bins,
          compute_catchment_bin,
          db_loc = db_fp,
          p = p,
          fun = compute_single_catchment,
          .options = furrr::furrr_options(
            globals = FALSE,
            seed = NULL,
            scheduling = Inf
          )
        )
        catch <- do.call(rbind, unlist(catch, recursive = FALSE))
        catch <- catch[!is.na(catch$link_id), ]

        if (nrow(catch) > 0) {
          sf::write_sf(
            catch,
            db_fp,
            layer = "Catchment_poly",
            delete_dsn = FALSE,
            delete_layer = FALSE,
            append = TRUE
          )
          .index_link_id(db_fp, "Catchment_poly")
        }
      }
    })
  }

  if (!return) {
    return(invisible(NULL))
  }

  out <- sf::read_sf(
    db_fp,
    query = .build_sql_in("Catchment_poly", "link_id", target_link_ids)
  )
  out <- out[order(match(as.character(out$link_id), target_link_ids)), ]
  sf::st_as_sf(out)
}

#' Link IDs already present in `Catchment_poly`
#' @noRd
.cached_catchment_ids <- function(db_fp, ihydro_tbl) {
  if (!"Catchment_poly" %in% ihydro_tbl$layer_name) {
    return(character(0))
  }
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  ids <- DBI::dbGetQuery(con, "SELECT DISTINCT link_id FROM Catchment_poly")
  as.character(ids$link_id)
}

#' Order link IDs by number of upstream subbasins, largest first
#' @noRd
.order_by_catchment_cost <- function(db_fp, link_ids) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_fp)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  cost <- DBI::dbGetQuery(
    con,
    "SELECT pour_point_id, COUNT(*) AS n FROM us_flowpaths GROUP BY pour_point_id"
  )
  n <- cost$n[match(link_ids, as.character(cost$pour_point_id))]
  n[is.na(n)] <- 0
  o <- order(-n)
  structure(link_ids[o], cost = n[o])
}

#' Greedy (longest-processing-time) assignment of links to bins
#' @param ids Link IDs, sorted by decreasing cost.
#' @param cost Costs matching `ids`.
#' @noRd
.balance_bins <- function(ids, cost, n_bins) {
  n_bins <- max(1L, min(as.integer(n_bins), length(ids)))
  load <- numeric(n_bins)
  bin <- integer(length(ids))
  for (i in seq_along(ids)) {
    j <- which.min(load)
    bin[i] <- j
    load[j] <- load[j] + max(cost[i], 1)
  }
  unname(split(ids, bin))
}

# ── Worker for a bin of catchments ────────────────────────────────────────────

#' @noRd
compute_catchment_bin <- carrier::crate(
  function(ids, db_loc, p, fun) {
    lapply(ids, fun, db_loc = db_loc, p = p)
  }
)


# ── Worker for single-catchment computation ───────────────────────────────────

#' @noRd
compute_single_catchment <- carrier::crate(
  function(link_id, db_loc, p) {
    `%>%` <- magrittr::`%>%`

    con <- DBI::dbConnect(RSQLite::SQLite(), db_loc)

    query <- dplyr::tbl(con, "us_flowpaths") %>%
      dplyr::filter(pour_point_id %in% local(link_id)) %>%
      dplyr::rename(link_id = origin_link_id) %>%
      dplyr::left_join(
        dplyr::tbl(con, "Subbasins_poly") %>% dplyr::select(link_id, geom),
        by = "link_id"
      ) %>%
      dplyr::show_query() %>%
      utils::capture.output() %>%
      utils::tail(-1) %>%
      paste(collapse = "")

    DBI::dbDisconnect(con)

    s1 <- suppressWarnings(sf::read_sf(db_loc, query = query))

    # The exact union of the upstream subbasins, one MULTIPOLYGON per link.
    # Parts that touch only at a corner (D8 flow passes diagonally) stay
    # separate parts of the same feature, and cells that drain elsewhere stay
    # out as holes. No buffering: buffers leave slivers in outside cells and
    # fill pockets. Always MULTIPOLYGON, so every row of the GeoPackage layer
    # has the same geometry type.
    out_geom <- sf::st_cast(
      sf::st_union(sf::st_geometry(s1)),
      "MULTIPOLYGON"
    )

    out_sf <- sf::st_sf(
      link_id = link_id,
      geom = out_geom,
      crs = sf::st_crs(s1)
    )

    p()

    return(out_sf)
  }
)
