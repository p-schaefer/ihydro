#' Get the upstream catchments of links or sampling points
#'
#' Returns the catchment of each requested link: the union of its subbasin
#' and the subbasins of all links upstream of it. Catchments are stored in
#' the `Catchment_poly` layer of the GeoPackage when they are first computed,
#' and read from there afterwards.
#'
#' @details
#' Catchments that are not stored yet are computed in parallel over the
#' workers of the current [future::plan()], and written to the GeoPackage by
#' the main process.
#'
#' @param input An `ihydro` object from [trace_flowpaths()] or
#'   [process_hydrology()].
#' @param sample_points Character vector of site IDs (values of the
#'   `site_id_col` column given to [generate_vectors()]), or `NULL` (default).
#' @param link_id Character vector of link IDs, or `NULL` (default). With both
#'   `sample_points` and `link_id` `NULL`, all links are used; with both
#'   given, the links of either.
#' @param temp_dir Character, or `NULL` (default) for a new temporary
#'   directory. Directory for intermediate files. It is removed at the end
#'   only if this call created it.
#' @param verbose Logical. If `TRUE`, progress messages are printed. Default
#'   `FALSE`.
#' @param return Logical. If `FALSE`, the catchments are only computed and
#'   stored, and `NULL` is returned invisibly. Default `TRUE`.
#'
#' @return An `sf` object with one `MULTIPOLYGON` row per requested link
#'   (`link_id`), in the order of the request: the exact union of the link's
#'   upstream subbasins.
#'
#' @seealso [trace_flowpaths()] for the upstream links of each link, and
#'   [fasttrib_points()] to summarise landscape layers over catchments.
#'
#' @examples
#' \dontrun{
#' # A stream network with sampling points, from the example data
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = file.path(tempdir(), "hydro.gpkg"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   burn_depth = 5,
#'   depression_corr = "breach",
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250,
#'   break_on_noSnap = FALSE
#' )
#'
#' # The catchments of three sampling points
#' catchments <- get_catchment(hydro, sample_points = c("1", "25", "80"))
#'
#' plot(sf::st_geometry(catchments), border = "red")
#' plot(sf::st_geometry(read_ihydro(hydro, "stream_lines")), col = "blue", add = TRUE)
#'
#' # The catchments of links, by their link IDs
#' links <- read_ihydro(hydro, "stream_links_attr")
#' get_catchment(hydro, link_id = links$link_id[1:3])
#' }
#'
#' @export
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
  target_ids <- .resolve_targets(
    db_fp = db_fp,
    sample_points = sample_points,
    link_id = link_id
  )
  target_link_ids <- unique(as.character(target_ids$link_id))
  target_link_ids <- target_link_ids[!is.na(target_link_ids)]

  still_needed <- target_link_ids[!target_link_ids %in% existing_ids]
  n_cached <- length(target_link_ids) - length(still_needed)

  if (length(still_needed) > 0) {
    if (!"us_flowpaths" %in% ihydro_tbl$layer_name) {
      cli::cli_abort(c(
        "{.arg input} has no flow paths, which catchments are built from.",
        "i" = "Run {.fn trace_flowpaths} (or {.fn process_hydrology}) first."
      ))
    }
    .say(verbose, "Generating catchments for {.val {length(still_needed)}} targets ({.val {n_cached}} already cached).")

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
          .catchment_bin_worker,
          db_loc = db_fp,
          p = p,
          fun = .catchment_worker,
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

#' Compute the catchments of a bin of links (parallel worker)
#' @noRd
.catchment_bin_worker <- carrier::crate(
  function(ids, db_loc, p, fun) {
    lapply(ids, fun, db_loc = db_loc, p = p)
  }
)


# ── Worker for single-catchment computation ───────────────────────────────────

#' Union the upstream subbasins of one link into its catchment (parallel worker)
#' @noRd
.catchment_worker <- carrier::crate(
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
      # sql_render(), not the printed show_query(): with colour output on
      # (e.g. R_CLI_NUM_COLORS, as pkgdown and some IDEs set), dbplyr
      # highlights the printed SQL with ANSI codes, which GDAL cannot parse.
      dbplyr::sql_render() %>%
      as.character()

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
