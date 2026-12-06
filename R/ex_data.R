#' Load an example data layer
#'
#' Loads one of the example layers that come with the package: a DEM, mapped
#' streams, sampling sites and landscape layers of a small area in North
#' Carolina, USA.
#'
#' @details
#' The layers are those of the 'openSTARS' package
#' (<https://github.com/MiKatt/openSTARS>), and are read from a zip archive
#' in the package:
#' - `"elev_ned_30m.tif"`: elevation (DEM), 30 m cells;
#' - `"streams.shp"`: mapped streams;
#' - `"sites_nc.shp"`: sampling sites, with `site_id` and a response `value`;
#' - `"landuse_r.tif"`: land use classes (raster);
#' - `"geology.shp"`: geology polygons;
#' - `"lakes.shp"`: lake polygons;
#' - `"pointsources.shp"`: point sources.
#'
#' @param layer Character. The layer to load; one of the file names listed in
#'   Details. Default `"elev_ned_30m.tif"`.
#'
#' @return A `SpatRaster` for the `.tif` layers, and a `SpatVector` for the
#'   `.shp` layers.
#'
#' @seealso [process_hydrology()], whose examples use these layers.
#'
#' @examples
#' \dontrun{
#' dem <- ex_data("elev_ned_30m.tif")
#' streams <- ex_data("streams.shp")
#'
#' terra::plot(dem)
#' terra::plot(streams, col = "blue", add = TRUE)
#' }
#'
#' @export
ex_data <- function(
  layer = c(
    "elev_ned_30m.tif",
    "geology.shp",
    "lakes.shp",
    "landuse_r.tif",
    "pointsources.shp",
    "sites_nc.shp",
    "streams.shp"
  )
) {
  layer <- match.arg(layer)

  ex_files <- system.file(
    "extdata",
    "openSTARS_data.zip",
    package = "ihydro"
  ) |>
    normalizePath() |>
    utils::unzip(list = TRUE)

  ex_files <- ex_files$Name[grepl("\\.shp|\\.tif", ex_files$Name)]
  if (!layer %in% basename(ex_files)) {
    cli::cli_abort(
      c(
        "{.arg layer} must be a valid example file name.",
        "i" = "Valid options are: {.val {basename(ex_files)}}."
      )
    )
  }

  final_file <- file.path(
    "/vsizip",
    system.file("extdata", "openSTARS_data.zip", package = "ihydro"),
    layer
  )

  file_ext <- function(x) {
    pos <- regexpr("\\.([[:alnum:]]+)$", x)
    ifelse(pos > -1L, substring(x, pos + 1L), "")
  }

  switch(
    file_ext(layer),
    "shp" = terra::vect(final_file),
    "tif" = terra::rast(final_file)
  )
}
