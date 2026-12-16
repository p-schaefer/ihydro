#' Open an ihydro GeoPackage, list its layers and read them
#'
#' The functions of the package write their results to a GeoPackage, and an
#' `ihydro` object stands for that file.
#' - `as.ihydro()` (or `as_ihydro()`) opens an existing GeoPackage as an
#'   `ihydro` object, to continue with one made in an earlier session.
#' - `ihydro_layers()` lists every raster, vector layer and table in it, with
#'   the group it belongs to: what has been computed so far, and the layer
#'   names to give to `read_ihydro()`.
#' - `read_ihydro()` reads one raster, vector layer or table.
#'
#' @details
#' An `ihydro` object does not hold the data: it is a list whose element
#' `outfile` is the path of the GeoPackage, and the layers are read from the
#' file when they are needed. `as_ihydro()` is the same function as
#' `as.ihydro()` under a snake case name.
#'
#' @section Groups of layers:
#' The groups (`data_group`) that `ihydro_layers()` gives:
#' - `hydro`: the DEM-derived rasters (`dem_*`) and the stream network
#'   (`stream_lines`, `stream_links`, `stream_points`, `Subbasins_poly`,
#'   `Catchment_poly` and the attribute tables);
#' - `flow_path`: the upstream and downstream lookup tables (`us_flowpaths`,
#'   `ds_flowpaths`);
#' - `pwise_dist`: the pairwise distance tables (`fcon_pwise_dist`,
#'   `funcon_pwise_dist`);
#' - `sample_points`: the sampling points as supplied and as snapped;
#' - `loi`: the layers of interest from [process_loi()];
#' - `iDW`: the inverse distance weights from [prep_weights()];
#' - `meta`: metadata (`site_id_col`, `loi_meta`, `unnest_catchment`, ...).
#'
#' @section How the layers were made:
#' A GeoPackage stores how its layers were made, in tables of the group `meta`:
#' - `ihydro_versions`: the versions of ihydro (`ihydro`) and WhiteboxTools
#'   (`whitebox_tools`; `NA` for a step that does not use it) that ran each step
#'   (`step`, the name of the function). A step that is run again replaces its
#'   row;
#' - `flowdir_settings`: the settings of [process_flowdir()];
#' - `pdist_settings`: the settings of [generate_pdist()];
#' - `loi_meta`: the layers made by [process_loi()];
#' - `weight_meta`: in a weight file, the function and the network that
#'   [prep_weights()] made the weights with.
#'
#' GeoPackages made by ihydro 0.2.2 and earlier do not have all of them.
#'
#' @section Link IDs:
#' `read_ihydro()` returns `link_id` as text (character) from every layer and
#' table, whatever type it is stored with: link IDs are numbers in the rasters
#' and some layers, and links split at sampling points have decimals
#' (`"10.1"`), so text is the form that can be matched across layers.
#'
#' @param file Character. Path of an existing GeoPackage (`.gpkg`).
#' @param input,ihydro An `ihydro` object.
#' @param layer Character. The name of the layer to read; one of the
#'   `layer_name`s listed by `ihydro_layers()`.
#' @param collect Logical. Only used for tables: if `TRUE` (default), the
#'   table is read into memory. If `FALSE`, a lazy `dplyr` query on the
#'   database is returned, which keeps the stored column types.
#'
#' @return
#' - `as.ihydro()`, `as_ihydro()`: an `ihydro` object, a list with the element
#'   `outfile`, the normalised path of the GeoPackage.
#' - `ihydro_layers()`: a data frame with one row per layer: `layer_name`, the
#'   name of the layer in the GeoPackage; `data_type`, `"Raster"`, `"Vector"`
#'   or `"Table"`; and `data_group`, its group (see Groups of layers).
#' - `read_ihydro()`: the layer, a `SpatRaster` for a raster, an `sf` object
#'   for a vector layer, and a tibble for a table.
#'
#' @seealso [print()][print.ihydro], [summary()][summary.ihydro] and
#'   [plot()][plot.ihydro] for an overview of an `ihydro` object, and
#'   [process_hydrology()] to make one from a DEM.
#'
#' @examples
#' \dontrun{
#' # A GeoPackage made from the example data
#' gpkg <- tempfile(fileext = ".gpkg")
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   threshold = 1000L,
#'   output_filename = gpkg
#' )
#'
#' # Later, or in a new session: open it again
#' hydro <- as.ihydro(gpkg)
#' hydro <- as_ihydro(gpkg) # the same
#'
#' # Its layers, and the hydrology layers only
#' layers <- ihydro_layers(hydro)
#' layers
#' layers[layers$data_group == "hydro", ]
#'
#' # A raster, a vector layer and a table
#' flow_accumulation <- read_ihydro(hydro, "dem_accum_d8")
#' stream_lines <- read_ihydro(hydro, "stream_lines")
#' link_attributes <- read_ihydro(hydro, "stream_links_attr")
#' }
#'
#' @name ihydro-access
#' @order 0
NULL

#' @rdname ihydro-access
#' @order 3
#' @export
ihydro_layers <- function(input) {
  .check_ihydro(input)

  con <- DBI::dbConnect(RSQLite::SQLite(), input$outfile)
  on.exit(DBI::dbDisconnect(con), add = TRUE)

  # Raster layers
  rast_lyrs <- dplyr::tbl(con, "gpkg_contents") |>
    dplyr::collect() |>
    dplyr::filter(grepl("gridded", data_type)) |>
    dplyr::transmute(layer_name = table_name, data_type = "Raster")

  # Vector layers (identified by rtree spatial index)
  all_tables <- DBI::dbListTables(con)

  vect_lyrs <- tibble::tibble(
    layer_name = gsub(
      "^rtree_|_geom$",
      "",
      all_tables[
        grepl("^rtree_", all_tables) &
          grepl("_geom$", all_tables)
      ]
    ),
    data_type = "Vector"
  )

  # Plain tables (everything else)
  exclude <- grepl("^rtree_|^gpkg_|^sqlite_|_geom$", all_tables) |
    all_tables %in% rast_lyrs$layer_name
  tbl_lyrs <- tibble::tibble(
    layer_name = all_tables[!exclude],
    data_type = "Table"
  ) |>
    dplyr::filter(
      !layer_name %in% vect_lyrs$layer_name,
      !layer_name %in% rast_lyrs$layer_name,
    )

  out <- dplyr::bind_rows(rast_lyrs, vect_lyrs, tbl_lyrs) |>
    dplyr::mutate(
      data_group = dplyr::case_when(
        grepl("^dem_", layer_name) ~ "hydro",
        grepl("iFLS|HAiFLS|iFLO|HAiFLO", layer_name) ~ "iDW",
        layer_name %in%
          c(
            "site_id_col",
            "DEM_Extent",
            "flowdir_settings",
            "ihydro_versions",
            "loi_meta",
            "pdist_settings",
            "unnest_catchment",
            "weight_meta",
            "weight_targets"
          ) ~ "meta",
        layer_name %in%
          c("snapped_points", "original_points") ~ "sample_points",
        layer_name %in%
          c(
            "Elevation",
            "stream_links",
            "stream_lines",
            "stream_lines_virtual",
            "stream_points",
            "Subbasins_poly",
            "Catchment_poly",
            "stream_points_attr",
            "stream_links_attr"
          ) ~ "hydro",
        layer_name %in% c("ds_flowpaths", "us_flowpaths") ~ "flow_path",
        layer_name %in%
          c("funcon_pwise_dist", "fcon_pwise_dist") ~ "pwise_dist",
        TRUE ~ "loi"
      )
    ) |>
    dplyr::arrange(data_type, data_group)

  out <- as.data.frame(out)

  return(out)
}


#' @rdname ihydro-access
#' @order 4
#' @export
read_ihydro <- function(ihydro, layer, collect = TRUE) {
  if (!is.character(layer)) {
    cli::cli_abort("{.arg layer} must be a character string.")
  }
  if (length(layer) != 1L) {
    cli::cli_abort(
      "{.arg layer} must be a single string, not a vector of length {length(layer)}."
    )
  }
  .check_ihydro(ihydro)
  .check_ihydro_layer(ihydro, layer)

  layer_list <- ihydro_layers(ihydro)

  layer_sel <- dplyr::filter(layer_list, layer_name == layer)

  if (nrow(layer_sel) == 0) {
    if (layer == "site_id_col") {
      return(tibble::tibble(site_id_col = NA_character_)[FALSE, ])
    }
  }
  out <- switch(
    layer_sel$data_type,
    "Raster" = .ihydro_extract_rast(ihydro, layer = layer),
    "Vector" = sf::read_sf(ihydro$outfile, layer = layer),
    "Table" = .ihydro_extract_tbl(ihydro, layer, collect),
    cli::cli_abort("Unknown data type for layer {.val {layer}}")
  )

  # `link_id` is text in every layer and table, whatever type it was stored
  # with. (A table read with `collect = FALSE` is a database query and keeps
  # the stored type.)
  if (is.data.frame(out) && "link_id" %in% names(out)) {
    out$link_id <- .link_id_chr(out$link_id)
  }

  return(out)
}


#' @rdname ihydro-access
#' @order 1
#' @export
as.ihydro <- function(file) {
  file <- normalizePath(file, mustWork = FALSE)
  if (!file.exists(file)) {
    cli::cli_abort("{.arg file} does not exist: {.path {file}}")
  }
  if (!grepl("\\.gpkg$", file)) {
    cli::cli_abort("{.arg file} must end in {.val .gpkg}.")
  }
  structure(list(outfile = file), class = "ihydro")
}

#' @rdname ihydro-access
#' @order 2
#' @export
as_ihydro <- as.ihydro
