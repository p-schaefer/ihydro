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
# \dontrun{
# A stream network with sampling points, from the example data
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "hydro.gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE
)
#> Error in process_flowdir(dem = dem, threshold = threshold, burn_streams = burn_streams,     burn_method = burn_method, burn_depth = burn_depth, burn_slope_dist = burn_slope_dist,     burn_slope_depth = burn_slope_depth, burn_slope_shape = burn_slope_shape,     stream_heads = stream_heads, virtual_dist = virtual_dist,     min_length = min_length, depression_corr = depression_corr,     breach_dist = breach_dist, return_products = return_products,     output_filename = output_filename, temp_dir = temp_dir, compress = compress,     verbose = verbose, ...): `output_filename` already exists.

# The catchments of three sampling points
catchments <- get_catchment(hydro, sample_points = c("1", "25", "80"))
#> Error: object 'hydro' not found

plot(sf::st_geometry(catchments), border = "red")
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'x' in selecting a method for function 'plot': object 'catchments' not found
plot(sf::st_geometry(read_ihydro(hydro, "stream_lines")), col = "blue", add = TRUE)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'x' in selecting a method for function 'plot': object 'hydro' not found

# The catchments of links, by their link IDs
links <- read_ihydro(hydro, "stream_links_attr")
#> Error: object 'hydro' not found
get_catchment(hydro, link_id = links$link_id[1:3])
#> Error: object 'hydro' not found
# }
```
