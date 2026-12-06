#' Print, summarise and plot an ihydro object
#'
#' @description
#' An `ihydro` object stands for a GeoPackage. These methods show what is in
#' it:
#' - `print()` lists the layers of the GeoPackage, by group;
#' - `summary()` reads the size of the DEM and of the stream network, and
#'   which steps of the workflow have been run;
#' - `plot()` draws a map of the stream network.
#'
#' @details
#' `summary()` counts rows in the GeoPackage and reads the header of one
#' raster; no layer is read into memory. The lengths and areas it returns are
#' in the units of the CRS of the DEM (normally meters and square meters);
#' printed, they are in kilometers when the CRS is in meters.
#'
#' `plot()` draws what the GeoPackage holds, from the bottom up: the
#' `background` raster, the subbasins, the stream lines (the stream cells of
#' `dem_streams_d8_sub` when the lines have not been made yet), the virtual
#' streams of a trimmed network, and the sampling points. For a GeoPackage
#' without a stream network (layers of interest, weights), its first raster
#' layers are plotted.
#'
#' @param x,object An `ihydro` object.
#' @param background Character. The raster drawn under the network:
#'   `"dem_final"` (default; the conditioned DEM), `"dem_accum_d8"` (the flow
#'   accumulation, on a log scale), or `"none"`.
#' @param ... For `plot()`, passed to [terra::plot()] for the background
#'   raster (e.g. `main` for a title, `col`, or
#'   `plg = list(title = "Elevation (m)")` for the title of the colour
#'   scale). Not used by `print()` and `summary()`.
#'
#' @return
#' - `print()` and `plot()`: `x`, invisibly.
#' - `summary()`: an object of class `summary.ihydro`, a list with the
#'   elements `file`, `file_size` (bytes), `layers` (as from
#'   [ihydro_layers()]), `dem` (`ncol`, `nrow`, `resolution`, `crs`,
#'   `in_meters`),
#'   `network` (`links`, `stream_cells`, `stream_length`, `virtual_length`,
#'   `outlets`, `subbasin_area`, `site_id_col`, `sites`), `steps` (a named
#'   logical vector of the steps that have been run), `catchments` (the
#'   number of cached catchments), `loi` (the numbers of `numeric` and
#'   `categorical` layers of interest) and `weights` (the weighting schemes
#'   with layers). Parts the GeoPackage does not have are `NULL`. It has a
#'   `print()` method.
#'
#' @seealso [ihydro_layers()] for the layers as a data frame, and
#'   [read_ihydro()] to read one.
#'
#' @examplesIf (interactive() || identical(Sys.getenv("IN_PKGDOWN"), "true")) && whitebox::check_whitebox_binary(silent = TRUE)
#' hydro <- process_hydrology(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   output_filename = tempfile(fileext = ".gpkg"),
#'   threshold = 500L,
#'   burn_streams = ex_data("streams.shp"),
#'   burn_depth = 5,
#'   depression_corr = "breach",
#'   points = ex_data("sites_nc.shp"),
#'   site_id_col = "site_id",
#'   snap_distance = 250, # one site is further than this from a stream,
#'   break_on_noSnap = FALSE # and is dropped with a warning
#' )
#'
#' # print(): the layers of the GeoPackage, by group
#' hydro
#'
#' # summary(): the size of the network, and the steps that have been run
#' summary(hydro)
#'
#' # the numbers behind it, in the units of the CRS
#' network <- summary(hydro)$network
#' network$links
#' network$stream_length / 1000 # km
#'
#' # plot(): a map of the network over the DEM ...
#' plot(hydro)
#'
#' # ... or over the flow accumulation (log10 of the upstream cells)
#' plot(hydro, background = "dem_accum_d8")
#'
#' # Layers of interest have no stream network: plot() draws the rasters
#' landcover <- ex_data("landuse_r.tif")
#' names(landcover) <- "LC"
#' loi <- process_loi(
#'   dem = ex_data("elev_ned_30m.tif"),
#'   cat_inputs = list(landcover = landcover),
#'   output_filename = tempfile(fileext = ".gpkg")
#' )
#' summary(loi)
#' plot(loi)
#'
#' @name ihydro-methods
NULL

#' @rdname ihydro-methods
#' @export
print.ihydro <- function(x, ...) {
  cat("<ihydro> ", x$outfile, "\n", sep = "")
  if (!file.exists(x$outfile)) {
    cat("  The GeoPackage does not exist.\n")
    return(invisible(x))
  }

  layers <- ihydro_layers(x)
  groups <- split(layers$layer_name, layers$data_group)
  # in the order of the workflow
  workflow <- c("hydro", "sample_points", "flow_path", "pwise_dist", "loi", "iDW", "meta")
  groups <- groups[order(match(names(groups), workflow))]
  labels <- sprintf("%s (%d):", names(groups), lengths(groups))
  for (i in seq_along(groups)) {
    cat(
      "  ",
      formatC(labels[i], width = -max(nchar(labels))),
      " ",
      .abbreviate_list(groups[[i]], 6),
      "\n",
      sep = ""
    )
  }

  products <- setdiff(names(x), "outfile")
  if (length(products) > 0L) {
    cat("Also held in this object: ", .abbreviate_list(products, 8), "\n", sep = "")
  }
  cat("See summary() for an overview, and read_ihydro() to read a layer.\n")
  invisible(x)
}

#' @rdname ihydro-methods
#' @export
summary.ihydro <- function(object, ...) {
  .check_ihydro(object)
  layers <- ihydro_layers(object)
  has <- function(layer) layer %in% layers$layer_name

  con <- DBI::dbConnect(RSQLite::SQLite(), object$outfile)
  on.exit(DBI::dbDisconnect(con), add = TRUE)
  query <- function(sql) DBI::dbGetQuery(con, sql)[[1]]

  out <- list(
    file = object$outfile,
    file_size = file.size(object$outfile),
    layers = layers,
    dem = NULL,
    network = NULL,
    steps = c(
      "flow direction" = has("dem_d8"),
      "stream network" = has("stream_links_attr"),
      "subbasins" = has("Subbasins_poly"),
      "flow paths" = has("us_flowpaths"),
      "pairwise distances" = has("fcon_pwise_dist")
    ),
    catchments = NULL,
    loi = NULL,
    weights = NULL
  )

  raster_layers <- layers$layer_name[layers$data_type == "Raster"]
  if (length(raster_layers) > 0L) {
    grid <- terra::rast(
      object$outfile,
      intersect(c("dem_final", raster_layers), raster_layers)[1]
    )
    out$dem <- list(
      ncol = terra::ncol(grid),
      nrow = terra::nrow(grid),
      resolution = terra::res(grid),
      crs = terra::crs(grid, describe = TRUE)$name,
      in_meters = isTRUE(terra::linearUnits(grid) == 1)
    )
  }

  if (has("stream_links_attr")) {
    columns <- DBI::dbListFields(con, "stream_links_attr")
    total <- function(column) {
      if (!column %in% columns) {
        return(NA_real_)
      }
      as.numeric(query(sprintf("SELECT SUM(%s) FROM stream_links_attr", column)))
    }
    site_id_col <- .read_site_id_col(object$outfile)
    has_sites <- length(site_id_col) == 1L &&
      site_id_col != "link_id" &&
      site_id_col %in% columns
    out$network <- list(
      links = query("SELECT COUNT(*) FROM stream_links_attr"),
      stream_cells = if (has("stream_points_attr")) {
        query("SELECT COUNT(*) FROM stream_points_attr")
      } else {
        NA_integer_
      },
      stream_length = total("link_lngth"),
      virtual_length = total("virt_lngth"),
      outlets = if ("dslink_id1" %in% columns) {
        query("SELECT COUNT(*) FROM stream_links_attr WHERE dslink_id1 IS NULL")
      } else {
        query("SELECT COUNT(*) FROM stream_links_attr")
      },
      subbasin_area = total("sbbsn_area"),
      site_id_col = if (has_sites) site_id_col else NULL,
      sites = if (has_sites) {
        query(sprintf(
          "SELECT COUNT(*) FROM stream_links_attr WHERE \"%s\" IS NOT NULL AND \"%s\" != ''",
          site_id_col,
          site_id_col
        ))
      } else {
        0L
      }
    )
  }

  if (has("Catchment_poly")) {
    out$catchments <- query("SELECT COUNT(DISTINCT link_id) FROM Catchment_poly")
  }
  if (has("loi_meta")) {
    loi_type <- DBI::dbGetQuery(con, "SELECT loi_type FROM loi_meta")$loi_type
    out$loi <- list(
      numeric = sum(loi_type == "num_rast"),
      categorical = sum(loi_type == "cat_rast")
    )
  }
  weight_layers <- layers$layer_name[layers$data_group == "iDW"]
  if (length(weight_layers) > 0L) {
    out$weights <- unique(sub("_unn_group.*$", "", weight_layers))
  }

  structure(out, class = "summary.ihydro")
}

#' @rdname ihydro-methods
#' @export
print.summary.ihydro <- function(x, ...) {
  number <- function(value, digits = 0) {
    format(round(value, digits), big.mark = ",", nsmall = digits, trim = TRUE)
  }
  row <- function(label, value) {
    cat("  ", formatC(label, width = -19), value, "\n", sep = "")
  }

  # kilometers when the CRS is in meters, otherwise the units of the CRS
  in_meters <- isTRUE(x$dem$in_meters)
  length_of <- function(value) {
    if (in_meters) paste(number(value / 1000, 1), "km") else number(value, 1)
  }
  area_of <- function(value) {
    if (in_meters) paste(number(value / 1e6, 2), "km2") else number(value, 1)
  }

  cat("<ihydro> ", x$file, " (", number(x$file_size / 1024^2, 1), " MB)\n", sep = "")

  if (!is.null(x$dem)) {
    cat("Grid\n")
    row("Cells", paste(number(x$dem$ncol), "x", number(x$dem$nrow)))
    row("Resolution", paste(format(x$dem$resolution), collapse = " x "))
    row("CRS", x$dem$crs)
  }

  done <- names(x$steps)[x$steps]
  if (length(done) > 0L) {
    cat("Steps run\n")
    row("", paste(done, collapse = ", "))
  }

  network <- x$network
  if (!is.null(network)) {
    cat("Stream network\n")
    row("Links", number(network$links))
    row("Outlets", number(network$outlets))
    if (!is.na(network$stream_cells)) {
      row("Stream cells", number(network$stream_cells))
    }
    row("Stream length", length_of(network$stream_length))
    if (!is.na(network$virtual_length) && network$virtual_length > 0) {
      row("  of it virtual", length_of(network$virtual_length))
    }
    if (!is.na(network$subbasin_area)) {
      row("Subbasin area", area_of(network$subbasin_area))
    }
    if (!is.null(network$site_id_col)) {
      row("Sampling points", paste0(number(network$sites), " (", network$site_id_col, ")"))
    }
  }

  if (!is.null(x$catchments)) {
    cat("Cached catchments\n")
    row("Links", number(x$catchments))
  }
  if (!is.null(x$loi)) {
    cat("Layers of interest\n")
    row("Numeric", number(x$loi$numeric))
    row("Categorical", number(x$loi$categorical))
  }
  if (!is.null(x$weights)) {
    cat("Weights\n")
    row("Schemes", paste(x$weights, collapse = ", "))
  }
  invisible(x)
}

#' @rdname ihydro-methods
#' @export
plot.ihydro <- function(
  x,
  background = c("dem_final", "dem_accum_d8", "none"),
  ...
) {
  .check_ihydro(x)
  background <- rlang::arg_match(background)
  layers <- ihydro_layers(x)
  has <- function(layer) layer %in% layers$layer_name
  vector_layer <- function(layer) terra::vect(read_ihydro(x, layer))

  has_network <- has("stream_lines") || has("dem_streams_d8_sub")
  if (!has_network) {
    # layers of interest or weights: show the first rasters
    raster_layers <- layers$layer_name[layers$data_type == "Raster"]
    if (length(raster_layers) == 0L) {
      cli::cli_abort("{.arg x} has no stream network and no rasters to plot.")
    }
    shown <- utils::head(raster_layers, 9)
    .plot_with_defaults(
      terra::rast(lapply(shown, function(l) read_ihydro(x, l))),
      given = list(...),
      # room on the right of each panel for its colour scale
      defaults = list(
        col = .map_colours$ramp(60),
        axes = FALSE,
        box = TRUE,
        mar = c(0.5, 0.5, 2, 5)
      )
    )
    return(invisible(x))
  }

  # ── Background ──────────────────────────────────────────────────────────
  # A title goes above the key, which sits on the top edge of the map
  given <- list(...)
  title <- given$main
  given$main <- NULL
  top_margin <- if (is.null(title)) 3 else 4.5

  if (background != "none" && has(background)) {
    under <- read_ihydro(x, background)
    scale_title <- "Elevation"
    if (background == "dem_accum_d8") {
      under <- log10(under + 1)
      scale_title <- "Upstream cells (log10)"
    }
    # light greys, so that the network stands out; room above for the key
    .plot_with_defaults(
      under,
      given = given,
      defaults = list(
        col = grDevices::grey(seq(0.98, 0.55, length.out = 60)),
        mar = c(2, 2, top_margin, 6),
        plg = list(title = scale_title, title.cex = 0.8)
      )
    )
  } else {
    terra::plot(
      vector_layer("DEM_Extent"),
      border = "grey60",
      mar = c(2, 2, top_margin, 1)
    )
  }
  if (!is.null(title)) {
    graphics::mtext(title, side = 3, line = 1.8, adj = 0, font = 2, cex = 1.1)
  }

  # ── The network, from the bottom up ─────────────────────────────────────
  key <- list(label = character(0), col = character(0), lwd = numeric(0), pch = numeric(0))
  add_key <- function(label, col, lwd = NA, pch = NA) {
    key$label <<- c(key$label, label)
    key$col <<- c(key$col, col)
    key$lwd <<- c(key$lwd, lwd)
    key$pch <<- c(key$pch, pch)
  }
  colours <- .map_colours

  if (has("Subbasins_poly")) {
    terra::lines(vector_layer("Subbasins_poly"), col = colours$subbasins, lwd = 0.6)
    add_key("Subbasins", colours$subbasins, lwd = 0.6)
  }
  if (has("stream_lines")) {
    terra::lines(vector_layer("stream_lines"), col = colours$streams, lwd = 2)
  } else {
    stream_cells <- terra::as.points(read_ihydro(x, "dem_streams_d8_sub"))
    terra::points(stream_cells, col = colours$streams, pch = 15, cex = 0.2)
  }
  add_key("Streams", colours$streams, lwd = 2)
  if (has("stream_lines_virtual")) {
    terra::lines(vector_layer("stream_lines_virtual"), col = colours$virtual, lwd = 2.5)
    add_key("Virtual streams", colours$virtual, lwd = 2.5)
  }
  if (has("snapped_points")) {
    terra::points(vector_layer("snapped_points"), pch = 21, bg = "white", col = "black", cex = 1.1)
    add_key("Sampling points", "black", pch = 21)
  }

  # the key, in a row above the top left corner of the map
  map <- terra::ext(vector_layer("DEM_Extent"))
  graphics::legend(
    x = terra::xmin(map),
    y = terra::ymax(map),
    yjust = 0,
    legend = key$label,
    col = key$col,
    lty = ifelse(is.na(key$lwd), NA, 1),
    lwd = key$lwd,
    pch = key$pch,
    pt.bg = "white",
    horiz = TRUE,
    xpd = NA,
    bty = "n",
    cex = 0.85
  )
  invisible(x)
}

#' Colours of the maps drawn by [plot.ihydro()]
#'
#' Blue and orange that stay apart for readers with a colour vision
#' deficiency; the subbasin outlines stay in the background.
#' @noRd
.map_colours <- list(
  streams = "#257de0",
  virtual = "#f47230",
  subbasins = "grey45",
  # one hue, light to dark, for the values of a raster
  ramp = function(n) grDevices::colorRampPalette(c("#dbe9fa", "#257de0", "#0d3b73"))(n)
)

#' [terra::plot()] with defaults that the caller's arguments override
#'
#' @param x `SpatRaster`.
#' @param given Named list of the arguments of the caller of [plot.ihydro()].
#' @param defaults Named list of arguments used unless they are in `given`.
#'   For `plg` (the arguments of the colour scale), the two are merged.
#' @noRd
.plot_with_defaults <- function(x, given, defaults) {
  if (is.list(given$plg) && is.list(defaults$plg)) {
    given$plg <- utils::modifyList(defaults$plg, given$plg)
  }
  do.call(terra::plot, c(list(x), utils::modifyList(defaults, given)))
}

#' The first `n` of a set of names, and how many more there are
#' @noRd
.abbreviate_list <- function(x, n) {
  shown <- paste(utils::head(x, n), collapse = ", ")
  if (length(x) > n) {
    shown <- paste0(shown, ", ... (", length(x) - n, " more)")
  }
  shown
}
