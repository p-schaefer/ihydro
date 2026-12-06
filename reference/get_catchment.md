# Get the upstream catchments of links or sampling points

Returns the catchment of each requested link: the union of its subbasin
and the subbasins of all links upstream of it. Catchments are stored in
the `Catchment_poly` layer of the GeoPackage when they are first
computed, and read from there afterwards.

## Usage

``` r
get_catchment(
  input,
  sample_points = NULL,
  link_id = NULL,
  temp_dir = NULL,
  verbose = FALSE,
  return = TRUE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md).

- sample_points:

  Character vector of site IDs (values of the `site_id_col` column given
  to
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)),
  or `NULL` (default).

- link_id:

  Character vector of link IDs, or `NULL` (default). With both
  `sample_points` and `link_id` `NULL`, all links are used; with both
  given, the links of either.

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

- return:

  Logical. If `FALSE`, the catchments are only computed and stored, and
  `NULL` is returned invisibly. Default `TRUE`.

## Value

An `sf` object with one `MULTIPOLYGON` row per requested link
(`link_id`), in the order of the request: the exact union of the link's
upstream subbasins.

## Details

Catchments that are not stored yet are computed in parallel over the
workers of the current
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
and written to the GeoPackage by the main process.

## See also

[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
for the upstream links of each link, and
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
to summarise landscape layers over catchments.

## Examples

``` r
if (FALSE) { # \dontrun{
# A stream network with sampling points, from the example data
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "hydro.gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE
)

# The catchments of three sampling points
catchments <- get_catchment(hydro, sample_points = c("1", "25", "80"))

plot(sf::st_geometry(catchments), border = "red")
plot(sf::st_geometry(read_ihydro(hydro, "stream_lines")), col = "blue", add = TRUE)

# The catchments of links, by their link IDs
links <- read_ihydro(hydro, "stream_links_attr")
get_catchment(hydro, link_id = links$link_id[1:3])
} # }
```
