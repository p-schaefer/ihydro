#' Trace the upstream and downstream flow paths of every link
#'
#' Finds, for every stream link, all links downstream and all links upstream
#' of it, and stores them as lookup tables in the GeoPackage. Catchments,
#' landscape attributes and in-stream distances are all built on these
#' tables. Optionally computes pairwise in-stream distances with
#' [generate_pdist()]. This is the third step of the hydrology workflow.
#'
#' @details
#' The downstream path of a link is followed through the downstream links
#' recorded by [generate_vectors()] (`dslink_id1` in `stream_links_attr`),
#' tributary by tributary, starting with the tributaries that leave the
#' network. The upstream paths are the downstream paths read in reverse.
#' Every link is on its own path: it is its own first downstream and upstream
#' link.
#'
#' The function also groups the links so that no two catchments in a group
#' overlap (`unnest_catchment`). [prep_weights()] stores the outlet-targeted
#' weights of each group in one raster.
#'
#' Running the function again replaces the tables.
#'
#' @param input An `ihydro` object from [generate_vectors()].
#' @param temp_dir Character, or `NULL` (default) for a new temporary
#'   directory. Directory for intermediate files. It is removed at the end
#'   only if this call created it.
#' @param pwise_dist Logical. If `TRUE`, pairwise in-stream distances are
#'   computed with [generate_pdist()]. Default `FALSE`.
#' @param pwise_all_links Logical. Only used with `pwise_dist`: if `TRUE`,
#'   distances are computed between all links; if `FALSE` (default), only from
#'   the links that end at a sampling point. Passed to [generate_pdist()].
#' @param pwise_position Character. Only used with `pwise_dist`: where on each
#'   link the distances are measured from, `"site_outlet"` (default),
#'   `"midpoint"` or `"outlet"`. Passed to [generate_pdist()] as `position`.
#' @param return_products Logical. If `TRUE`, the tables are also returned in
#'   the result (`us_flowpaths`, `ds_flowpaths`, `unnest_catchments`, and the
#'   distance tables with `pwise_dist`). Default `FALSE`.
#' @param verbose Logical. If `TRUE`, progress messages are printed. Default
#'   `FALSE`.
#'
#' @return The `ihydro` object `input`. Its GeoPackage gains the tables
#' - `ds_flowpaths`: one row per link (`origin_link_id`) and link downstream
#'   of it (`destination_link_id`);
#' - `us_flowpaths`: one row per link (`pour_point_id`) and link upstream of
#'   it (`origin_link_id`);
#' - `unnest_catchment`: the group (`unn_group`) of every link (`link_id`);
#' - `fcon_pwise_dist` and `funcon_pwise_dist`: with `pwise_dist`, the
#'   pairwise distances (see [generate_pdist()]).
#'
#' @seealso [generate_vectors()] for the previous step, [get_catchment()] and
#'   [generate_pdist()] for what the tables are used for, and
#'   [process_hydrology()] for the whole workflow in one call.
#'
#' @examples
#' \dontrun{
#' # A stream network with sampling points, from the example data
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   threshold = 1000L,
#'   burn_streams = ex_data("streams.shp"),
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250,
#'   break_on_noSnap = FALSE
#' )
#'
#' # process_hydrology() has already traced the flow paths; trace_flowpaths()
#' # is run on its own after generate_vectors(), or to add the distances
#' hydro <- trace_flowpaths(hydro, pwise_dist = TRUE)
#'
#' # The link that ends at the sampling point of site 20, in the middle of a
#' # network: tributaries upstream of it, and a long way to the outlet
#' sites <- read_ihydro(hydro, "snapped_points")
#' site <- sites[sites$site_id == "20", ]
#'
#' # All links upstream of it, and all links downstream of it
#' upstream <- read_ihydro(hydro, "us_flowpaths") |>
#'   dplyr::filter(pour_point_id == site$link_id)
#' downstream <- read_ihydro(hydro, "ds_flowpaths") |>
#'   dplyr::filter(origin_link_id == site$link_id)
#'
#' lines <- read_ihydro(hydro, "stream_lines")
#' plot(sf::st_geometry(lines), col = "grey70")
#' plot(
#'   sf::st_geometry(lines[lines$link_id %in% upstream$origin_link_id, ]),
#'   col = "blue", lwd = 2, add = TRUE
#' )
#' plot(
#'   sf::st_geometry(lines[lines$link_id %in% downstream$destination_link_id, ]),
#'   col = "red", lwd = 2, add = TRUE
#' )
#' plot(sf::st_geometry(site), pch = 21, bg = "white", cex = 1.5, add = TRUE)
#' legend(
#'   "bottomleft",
#'   legend = c("Upstream", "Downstream", "Site 20"),
#'   col = c("blue", "red", "black"), lwd = c(2, 2, NA), pch = c(NA, NA, 21),
#'   pt.bg = "white", bg = "white"
#' )
#' }
#'
#' @export
trace_flowpaths <- function(
  input,
  temp_dir = NULL,
  pwise_dist = FALSE,
  pwise_all_links = FALSE,
  pwise_position = c("site_outlet", "midpoint", "outlet"),
  return_products = FALSE,
  verbose = FALSE
) {
  .check_ihydro(input)
  pwise_position <- rlang::arg_match(pwise_position)
  .check_flag(verbose)
  .check_flag(pwise_dist)
  .check_flag(pwise_all_links)

  temp_dir <- .ensure_temp_dir(temp_dir)
  on.exit(.cleanup_temp_dir(temp_dir), add = TRUE)
  db_fp <- input$outfile

  site_id_col <- .read_site_id_col(db_fp)

  .trace_link_flowpaths(
    input = .read_link_attrs(input, site_id_col),
    verbose = verbose,
    db_loc = db_fp,
    site_id_col = site_id_col,
    temp_dir = temp_dir
  )

  if (pwise_dist) {
    input <- generate_pdist(
      input = input,
      verbose = verbose,
      return_products = return_products,
      pwise_all_links = pwise_all_links,
      position = pwise_position
    )
  }

  .say(verbose, "Calculating unnested catchments")
  .unnest_catchments(input)

  .clean_temp_files(temp_dir)

  if (return_products) {
    input$us_flowpaths <- read_ihydro(input, "us_flowpaths")
    input$ds_flowpaths <- read_ihydro(input, "ds_flowpaths")
    input$unnest_catchments <- read_ihydro(input, "unnest_catchment")
  }

  structure(input, class = "ihydro")
}


#' Trace the downstream and upstream flow paths of every link
#'
#' Writes the tables `ds_flowpaths` and `us_flowpaths` to the database.
#'
#' @param input Link attributes (`stream_links_attr`) with text link IDs.
#' @param db_loc Path of the GeoPackage.
#' @param site_id_col Name of the site ID column.
#' @param verbose,temp_dir As in [trace_flowpaths()].
#' @return `db_loc`, invisibly.
#' @noRd
.trace_link_flowpaths <- function(
  input,
  db_loc,
  site_id_col,
  verbose = FALSE,
  temp_dir = NULL
) {
  con <- DBI::dbConnect(RSQLite::SQLite(), db_loc)
  on.exit(DBI::dbDisconnect(con), add = TRUE)

  DBI::dbExecute(con, "DROP TABLE IF EXISTS ds_flowpaths")

  # Prepare tributary-level input table
  input_tib <- input |>
    tibble::as_tibble() |>
    dplyr::select(
      link_id,
      trib_id,
      link_lngth,
      sbbsn_area,
      USChnLn_Fr,
      tidyselect::starts_with("uslink_id"),
      tidyselect::starts_with("dslink_id"),
      tidyselect::starts_with("dstrib_id"),
      tidyselect::starts_with("ustrib_id")
    ) |>
    dplyr::filter(!is.na(link_id)) |>
    # Link IDs are text from here on, in one spelling (.link_id_chr()): they
    # are matched with each other and with the text IDs in the database
    dplyr::mutate(
      link_id = .link_id_chr(link_id),
      dplyr::across(tidyselect::starts_with("dslink_id"), .link_id_chr)
    ) |>
    tidyr::pivot_longer(
      cols = c(
        tidyselect::starts_with("uslink_id"),
        tidyselect::starts_with("ustrib_id")
      )
    ) |>
    dplyr::filter(
      dplyr::case_when(
        name %in% c("uslink_id1", "ustrib_id1") ~ TRUE,
        is.na(value) ~ FALSE,
        TRUE ~ TRUE
      )
    ) |>
    dplyr::mutate(
      name = ifelse(grepl("trib", name), "ustrib_id1", "uslink_id1")
    ) |>
    tidyr::pivot_wider(
      names_from = name,
      values_from = value,
      values_fn = list
    ) |>
    tidyr::unnest(cols = c(uslink_id1, ustrib_id1)) |>
    dplyr::select(-uslink_id1, -ustrib_id1) |>
    dplyr::distinct() |>
    dplyr::arrange(trib_id, USChnLn_Fr)

  # ── Downstream paths ────────────────────────────────────────────────────
  .say(verbose, "Calculating downstream flowpaths")

  progressr::with_progress(enable = verbose, {
    int_tribs <- input_tib |>
      dplyr::mutate(trib_id2 = trib_id) |>
      dplyr::group_by(trib_id) |>
      tidyr::nest() |>
      dplyr::ungroup() |>
      dplyr::mutate(
        join_id = furrr::future_map(
          data,
          .options = furrr::furrr_options(
            globals = FALSE,
            seed = NULL,
            scheduling = 1L
          ),
          carrier::crate(function(x) {
            dplyr::arrange(x, USChnLn_Fr) |>
              utils::tail(1) |>
              dplyr::select(dslink_id = dslink_id1, dstrib_id = dstrib_id1)
          })
        )
      ) |>
      tidyr::unnest(join_id) |>
      dplyr::mutate(
        join_USChnLn_Fr = input_tib$USChnLn_Fr[
          match(dslink_id, input_tib$link_id)
        ]
      )

    p <- progressr::progressor(steps = nrow(int_tribs))

    # Process exit tributaries (no downstream link)
    exit_tribs <- int_tribs |>
      dplyr::filter(is.na(dslink_id)) |>
      dplyr::select(trib_id, data) |>
      dplyr::mutate(p = list(p)) |>
      dplyr::mutate(
        data2 = furrr::future_map2(
          data,
          p,
          .options = furrr::furrr_options(
            globals = FALSE,
            seed = NULL,
            scheduling = 1L
          ),
          carrier::crate(function(x, p) {
            x <- x |>
              dplyr::select(
                link_id,
                trib_id = trib_id2,
                link_lngth,
                sbbsn_area,
                USChnLn_Fr
              )
            ids <- stats::setNames(x$link_id, x$link_id)
            out <- purrr::map(ids, function(y) {
              x[which(x$link_id == y):nrow(x), ] |>
                dplyr::mutate(origin_id = y)
            }) |>
              dplyr::bind_rows()
            p()
            out
          })
        )
      )

    exit_ds <- exit_tribs |>
      dplyr::select(data2) |>
      tidyr::unnest(data2)

    dplyr::copy_to(
      con,
      exit_ds |>
        dplyr::select(
          destination_link_id = link_id,
          origin_link_id = origin_id
        ),
      "ds_flowpaths",
      overwrite = TRUE,
      temporary = FALSE,
      indexes = c("destination_link_id", "origin_link_id"),
      analyze = TRUE,
      in_transaction = TRUE
    )

    completed_tribs <- unique(exit_ds$trib_id)
    int_tribs <- dplyr::filter(int_tribs, !trib_id %in% completed_tribs)

    # Helper to look up existing downstream paths
    ds_lookup <- function(dslink_ids) {
      DBI::dbGetQuery(
        con,
        paste0(
          "SELECT * FROM ds_flowpaths WHERE origin_link_id IN (",
          paste0(DBI::dbQuoteString(con, unique(dslink_ids)), collapse = ","),
          ")"
        )
      ) |>
        dplyr::group_by(origin_link_id) |>
        tidyr::nest() |>
        dplyr::ungroup()
    }

    # Iteratively process remaining tributaries
    while (nrow(int_tribs) > 0) {
      batch <- int_tribs |>
        dplyr::filter(dstrib_id %in% completed_tribs) |>
        dplyr::mutate(p = list(p))

      # Every pass must complete at least one tributary. If none of the
      # remaining ones flows into a completed tributary, the links do not
      # form a network that drains to an outlet, and the loop would not end.
      if (nrow(batch) == 0L) {
        cli::cli_abort(c(
          "Could not trace the downstream flow path of {nrow(int_tribs)} tributar{?y/ies}.",
          "x" = "trib_id: {.val {utils::head(int_tribs$trib_id, 10)}}{if (nrow(int_tribs) > 10) ', ...' else ''}",
          "i" = "Their downstream links do not lead to a link without a downstream link. Rerun {.fn generate_vectors}."
        ))
      }

      ds_paths_raw <- ds_lookup(batch$dslink_id)
      ds_paths <- ds_paths_raw$data
      names(ds_paths) <- ds_paths_raw$origin_link_id
      batch$ds_path <- ds_paths[batch$dslink_id]

      batch <- batch |>
        dplyr::mutate(
          ds_path = furrr::future_pmap(
            list(data = data, ds_path = ds_path, p = p),
            .options = furrr::furrr_options(
              globals = FALSE,
              seed = NULL,
              scheduling = 1L
            ),
            carrier::crate(function(data, ds_path, p) {
              out <- dplyr::bind_rows(
                data |>
                  dplyr::select(link_id) |>
                  dplyr::rename(destination_link_id = link_id),
                ds_path
              ) |>
                dplyr::distinct()
              ids <- stats::setNames(data$link_id, data$link_id)
              out_list <- purrr::map2(
                ids,
                rep(list(out), length(ids)),
                function(y, x) {
                  dplyr::mutate(
                    x[which(x$destination_link_id == y):nrow(x), ],
                    origin_link_id = y
                  )
                }
              )
              p()
              dplyr::bind_rows(out_list)
            })
          )
        )

      new_rows <- batch |>
        dplyr::select(ds_path) |>
        tidyr::unnest(ds_path)

      DBI::dbAppendTable(con, "ds_flowpaths", new_rows)

      completed_tribs <- dplyr::tbl(con, "ds_flowpaths") |>
        dplyr::left_join(
          dplyr::tbl(con, "stream_links_attr") |>
            dplyr::select(link_id, trib_id),
          by = c("destination_link_id" = "link_id")
        ) |>
        dplyr::select(trib_id) |>
        dplyr::distinct() |>
        dplyr::collect() |>
        dplyr::pull(trib_id)

      int_tribs <- dplyr::filter(int_tribs, !trib_id %in% completed_tribs)
    }
  })

  # ── Upstream paths (reverse of downstream) ──────────────────────────────
  .say(verbose, "Calculating upstream flowpaths")
  dplyr::tbl(con, "ds_flowpaths") |>
    dplyr::select(pour_point_id = origin_link_id) |>
    dplyr::distinct() |>
    dplyr::full_join(
      dplyr::tbl(con, "ds_flowpaths"),
      by = c("pour_point_id" = "destination_link_id")
    ) |>
    .write_query_table(
      con = con,
      query = _,
      name = "us_flowpaths",
      types = c(pour_point_id = "TEXT", origin_link_id = "TEXT"),
      indexes = c("pour_point_id", "origin_link_id")
    )

  invisible(db_loc)
}

#' A short ID for a group of links, made from its members
#'
#' The same links always give the same ID (in any run, with any number of
#' workers, whatever the random seed), and other links give another ID, so a
#' weight file made for other groups is still refused. The user's random
#' number stream is not touched. The hash is of plain bytes, not of an R
#' object, so it does not change with the R version or platform. Letters
#' only, so no reader takes the ID for a number.
#' @noRd
.group_id <- function(link_ids, d = 12L) {
  key <- paste(sort(unique(as.character(link_ids)), method = "radix"), collapse = "\n")
  fp <- tempfile()
  on.exit(unlink(fp), add = TRUE)
  writeBin(charToRaw(enc2utf8(key)), fp)
  hex <- substr(rlang::hash_file(fp), 1L, d)
  chartr("0123456789abcdef", "abcdefghijklmnop", hex)
}

#' Group links so that no two catchments in a group overlap
#'
#' Two catchments overlap when one link is upstream of both pour points. The
#' groups are a greedy colouring of that overlap graph, written to the table
#' `unnest_catchment` (replacing the groups of an earlier run).
#'
#' @param input An `ihydro` object with `us_flowpaths`.
#' @return The groups (`link_id`, `unn_group`, `unn_group_size`), invisibly.
#' @noRd
.unnest_catchments <- function(input) {
  fp <- read_ihydro(input, "us_flowpaths")
  fp$connected <- 1

  fp <- tidyr::pivot_wider(
    fp,
    id_cols = "pour_point_id",
    names_from = "origin_link_id",
    values_from = "connected",
    values_fill = 0
  )

  fp_mat <- as.matrix(fp[, -1])
  rownames(fp_mat) <- fp$pour_point_id

  overlap_matrix <- Matrix::tcrossprod(fp_mat)

  # adjacency: 1 = overlap, 0 = no overlap
  adj <- overlap_matrix > 0
  diag(adj) <- FALSE

  g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected")
  groups <- igraph::greedy_vertex_coloring(g)
  group_meta <- data.frame(
    link_id = names(groups),
    unn_group = groups
  ) |>
    dplyr::group_by(unn_group) |>
    dplyr::mutate(
      unn_group = .group_id(link_id),
      unn_group_size = dplyr::n()
    ) |>
    dplyr::ungroup()

  sf::write_sf(
    group_meta,
    input$outfile,
    layer = "unnest_catchment",
    # replace the groups of an earlier run (they used to be added to)
    append = FALSE,
    delete_layer = TRUE,
    delete_dsn = FALSE
  )

  invisible(group_meta)
}
