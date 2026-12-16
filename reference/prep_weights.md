# Prepare inverse distance weights

Computes the weighting layers used by
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
for distance-weighted landscape attributes: stream-targeted weights
(iFLS, HAiFLS), which fall with the flow distance to the nearest stream,
and outlet-targeted weights (iFLO, HAiFLO), which fall with the flow
distance to the outlet of a catchment. The weights are written to a new
GeoPackage, which can be reused for any set of layers of interest.

## Usage

``` r
prep_weights(
  input,
  output_filename,
  sample_points = NULL,
  link_id = NULL,
  weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  inv_function = function(x) (x * 0.001 + 1)^-1,
  return_products = FALSE,
  mem_fraction = 0.5,
  temp_dir = NULL,
  verbose = FALSE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md).

- output_filename:

  Character. Path of the GeoPackage to write the weights to. It must end
  in `.gpkg` and not exist yet.

- sample_points:

  Character vector of site IDs (values of the `site_id_col` column given
  to
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)),
  or `NULL` (default).

- link_id:

  Character vector of link IDs, or `NULL` (default). With both
  `sample_points` and `link_id` `NULL`, the outlet-targeted weights of
  all links are computed; with both given, the links of either.

- weighting_scheme:

  Character vector. The weights to compute: any of `"iFLS"`, `"HAiFLS"`,
  `"iFLO"` and `"HAiFLO"`. Default: all of them.

- inv_function:

  Function of the flow distance (in meters) that gives the weight.
  Default `function(x) (x * 0.001 + 1)^-1`. Its code is stored in the
  weight file, but not the values of variables it takes from outside.

- return_products:

  Logical. If `TRUE`, the weight rasters are also returned in the
  result, one element per scheme: a single-layer `SpatRaster` for iFLS
  and HAiFLS, and for iFLO and HAiFLO a `SpatRaster` with one layer per
  unnested group. Default `FALSE`.

- mem_fraction:

  Not used (terra manages the memory of the per-group computations);
  kept for compatibility.

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

## Value

An `ihydro` object for the weight file. The GeoPackage holds the weight
rasters, the polygon `DEM_Extent`, and the tables

- `weight_targets`: the targets with outlet-targeted weights
  (`link_id`), their group (`unn_group`), and the stream cell they end
  at (`ID`, as in `stream_points`);

- `weight_meta`: the code of `inv_function`, and the
  `network_fingerprint` of the network the weights were made from;

- `ihydro_versions`: see
  [`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md).

## Details

The weighting layers follow the definitions of
[`hydroweight::hydroweight()`](https://rdrr.io/pkg/hydroweight/man/hydroweight.html),
with distances measured along the D8 flow path of `dem_final` and
`inv()` = `inv_function`:

- **iFLS** = `inv(flow distance to the nearest stream cell)`.

- **HAiFLS** = `iFLS * (dem_accum_d8 + 1)`, with stream cells set to
  `NA`.

- **iFLO** = `inv(flow distance to the target's outlet)`, for the cells
  of the target's upstream subbasins (`NA` elsewhere).

- **HAiFLO** = `iFLO * (dem_accum_d8 + 1)`, with the outlet cell set to
  `NA`.

Stream-targeted weights are one raster each, for the whole DEM.
Outlet-targeted weights differ for every target, and are computed only
for the requested targets (`sample_points`, `link_id`), in parallel over
the workers of the current
[`future::plan()`](https://future.futureverse.org/reference/plan.html).
They are stored unnested: the weights of targets whose catchments do not
overlap share one raster, one per group of the `unnest_catchment` table
(see
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)),
named `iFLO_unn_group<id>` and `HAiFLO_unn_group<id>`. The groups are
made for all links of the network, not only for the targets, so targets
whose catchments do not overlap can still be in different groups. The
catchments of a group that were not requested are `NA` in its raster.
The targets are listed in the table `weight_targets`, and
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
refuses an `iDW_file` that lacks the weights of its targets.

Weights belong to the network they were made from. The file stores which
one that is, and
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
refuses the weights for a network with other flow directions or streams.
It also refuses the outlet-targeted weights of a sampling point that was
moved after they were made. The stream-targeted weights do not depend on
the sampling points, and can still be used after points were added or
moved. Weight files made by ihydro 0.2.2 and earlier do not store their
network, and are used without this check.

Weight files made by ihydro 0.0.3 and earlier used a different (and for
many catchments wrong) iFLO/HAiFLO definition and should be rebuilt.

## See also

[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md),
which uses the weights (and computes them in a temporary file when it is
given none), and
[`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md).

## Examples

``` r
# \dontrun{
# A stream network with sampling points, from the example data
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = tempfile(fileext = ".gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE
)
#> Warning: Could not snap: 23, 30, 31, 59, 67

# Four sampling points whose catchments do not overlap
site_ids <- c("18", "47", "53", "80")
weights <- prep_weights(
  input = hydro,
  output_filename = tempfile(fileext = ".gpkg"),
  sample_points = site_ids,
  weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO")
)

ihydro_layers(weights)
#>                     layer_name data_type data_group
#> 1                         iFLS    Raster        iDW
#> 2                       HAiFLS    Raster        iDW
#> 3   iFLO_unn_groupbpomoelbkhbi    Raster        iDW
#> 4 HAiFLO_unn_groupbpomoelbkhbi    Raster        iDW
#> 5              ihydro_versions     Table       meta
#> 6                  weight_meta     Table       meta
#> 7               weight_targets     Table       meta
#> 8                   DEM_Extent    Vector       meta

# The stream-targeted weights of the whole DEM
terra::plot(read_ihydro(weights, "iFLS"))


# The outlet-targeted weights of a target are in the raster of its group.
# The four targets are in the same group, so one raster holds all four
# catchments, each weighted by the flow distance to its own outlet
targets <- read_ihydro(weights, "weight_targets")
targets
#> # A tibble: 4 × 4
#>     fid link_id unn_group       ID
#>   <int> <chr>   <chr>        <dbl>
#> 1     1 23.2    bpomoelbkhbi  1310
#> 2     2 46.1    bpomoelbkhbi  3357
#> 3     3 73.2    bpomoelbkhbi  2202
#> 4     4 95.1    bpomoelbkhbi  1213
iFLO <- read_ihydro(weights, paste0("iFLO_unn_group", targets$unn_group[1]))
terra::plot(iFLO)
sites <- read_ihydro(hydro, "snapped_points")
plot(
  sf::st_geometry(sites[sites$site_id %in% site_ids, ]),
  pch = 21, bg = "white", add = TRUE
)

# }
```
