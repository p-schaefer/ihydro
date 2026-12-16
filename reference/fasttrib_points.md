# Summarise landscape layers over upstream catchments

Computes landscape attributes for the catchments of links or sampling
points: summaries of the layers of interest (LOI) prepared by
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md),
over the whole catchment (lumped) or weighted by the inverse flow
distance to the streams or to the outlet. Returns one row per target,
and can write the table to a CSV file.

## Usage

``` r
fasttrib_points(
  input,
  out_filename = NULL,
  loi_file = NULL,
  loi_cols = NULL,
  iDW_file = NULL,
  sample_points = NULL,
  link_id = NULL,
  weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  loi_numeric_stats = c("mean", "sd", "variance", "median", "min", "max", "sum"),
  quantiles = NULL,
  mem_fraction = 0.5,
  n_batches = NULL,
  temp_dir = NULL,
  verbose = FALSE,
  ...
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md).

- out_filename:

  Character, or `NULL` (default) for no file. Path of a CSV file to
  write the attributes to.

- loi_file:

  The layers of interest: an `ihydro` object or the path of a GeoPackage
  from
  [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md).
  `NULL` (default) for the layers stored in `input`.

- loi_cols:

  Character vector of the layers to summarise (`loi_var_nms` in the
  `loi_meta` table), or `NULL` (default) for all.

- iDW_file:

  The weights: an `ihydro` object or the path of a GeoPackage from
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md),
  made from the network of `input`; weights of another network are an
  error. With `NULL` (default), the weights needed for the targets are
  computed in a temporary file.

- sample_points:

  Character vector of site IDs (values of the `site_id_col` column given
  to
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)),
  or `NULL` (default).

- link_id:

  Character vector of link IDs, or `NULL` (default). With both
  `sample_points` and `link_id` `NULL`, all links are used; with both
  given, the links of either.

- weighting_scheme:

  Character vector. Any of `"lumped"`, `"iFLS"`, `"HAiFLS"`, `"iFLO"`
  and `"HAiFLO"`. Default: all of them.

- loi_numeric_stats:

  Character vector. The statistics of numeric layers: any of `"mean"`,
  `"sd"`, `"variance"`, `"median"`, `"min"`, `"max"` and `"sum"`.
  Default: all of them. `"median"`, `"min"` and `"max"` (and
  `quantiles`) are only returned for the `"lumped"` scheme. Categorical
  layers are always summarised as the proportion of each class, whatever
  this argument.

- quantiles:

  Numeric vector of probabilities in \[0, 1\], or `NULL` (default) for
  none. Lumped quantiles of numeric layers.

- mem_fraction:

  Numeric between 0.1 and 0.9. The share of the RAM the function may
  use. When several runs share a machine, give each a small share (e.g.
  0.15). Default 0.5.

- n_batches:

  Integer, or `NULL` (default) for the number of targets divided by the
  number of workers. The number of tasks the lumped medians and
  quantiles are split into.

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

- ...:

  `inv_function`: the function of the flow distance that gives the
  weight, used when `iDW_file` is `NULL` (default
  `function(x) (x * 0.001 + 1)^-1`; see
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)).

## Value

A tibble with one row per target: `link_id`, the site ID column (if the
network has sampling points), and one column per layer, weighting scheme
and statistic, named

- `<layer>_<scheme>_<statistic>` for numeric layers, e.g.
  `slope_lumped_mean`, `slope_HAiFLO_sd`;

- `<layer>_lumped_q<100 * p>` for quantiles, e.g. `slope_lumped_q25`,
  `slope_lumped_q2.5`;

- `<class>_<scheme>_prop` for the classes of categorical layers, e.g.
  `LC_5_iFLS_prop`.

  The table is also written to `out_filename`, if given.

## Details

The function

1.  checks the LOI layers against the DEM, and resolves the targets
    (`sample_points`, `link_id`);

2.  checks that the weights in `iDW_file` are those of the network and
    the targets, or computes them in a temporary file with
    [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md);

3.  sums the cell values (and weighted values) of every layer per
    subbasin, and adds them up over each target's upstream subbasins.
    Outlet-targeted weights (iFLO, HAiFLO) are processed one unnested
    group at a time, on the group's extent;

4.  only for lumped medians and quantiles: reads the catchment polygons
    ([`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md))
    and summarises them with
    [`exactextractr::exact_extract()`](https://isciences.gitlab.io/exactextractr/reference/exact_extract.html);

5.  joins the attributes with the target IDs.

The work is spread over the workers of the current
[`future::plan()`](https://future.futureverse.org/reference/plan.html).

## Statistics

Only cells where both the layer and the weight are present are used.

- Lumped mean, min, max and sum are over the catchment's cells; lumped
  SD and variance are sample statistics (denominator `n - 1`).

- Distance-weighted means are `sum(w x) / sum(w)`. Distance-weighted SDs
  follow `distwtd_sd` of
  [`hydroweight::hydroweight_attributes()`](https://rdrr.io/pkg/hydroweight/man/hydroweight_attributes.html):
  `sqrt(sum(w (x - mu)^2) / (sum(w) (M - 1) / M))`, with `M` the number
  of cells with a non-zero weight. With equal weights this is the sample
  SD. SDs are `NA` with fewer than two such cells, and 0 for a constant
  layer.

- Categorical proportions are the share of the catchment's cells in each
  class (lumped), or `sum(w x) / sum(w)` over the cells with a weight.

The weighting layers are defined in
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md).

## Lumped medians and quantiles

They are computed with the coverage-weighted quantile of
[`exactextractr::exact_extract()`](https://isciences.gitlab.io/exactextractr/reference/exact_extract.html),
which interpolates between the distinct values found in a catchment.
They are exact for continuous layers without repeated values; otherwise
they are accurate to within about one step between adjacent distinct
values (roughly 1/k of the layer's range for a layer with k evenly
spaced values). For layers with few distinct values (as a rough guide,
fewer than about 10) the result barely reflects how much of the
catchment each value covers. Such layers are better supplied to
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
as `cat_inputs`, which gives the area proportion of each value.

## See also

[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
and
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
for the inputs,
[`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
for the catchments, and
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

# Layers of interest: slope (numeric) and land cover (categorical)
dem <- ex_data("elev_ned_30m.tif")
dem_fp <- tempfile(fileext = ".tif")
slope_fp <- tempfile(fileext = ".tif")
terra::writeRaster(dem, dem_fp)
whitebox::wbt_slope(dem = dem_fp, output = slope_fp)
# the layers are named, for readable column names (slope_lumped_mean, LC_1_...)
slope <- terra::rast(slope_fp)
names(slope) <- "slope"
landcover <- ex_data("landuse_r.tif")
names(landcover) <- "LC"
lc_fp <- tempfile(fileext = ".tif")
terra::writeRaster(landcover, lc_fp)

loi <- process_loi(
  dem = dem,
  num_inputs = list(slope = slope),
  cat_inputs = list(landcover = lc_fp),
  output_filename = tempfile(fileext = ".gpkg")
)

# Attributes of three sampling points
attributes <- fasttrib_points(
  input = hydro,
  out_filename = tempfile(fileext = ".csv"),
  loi_file = loi,
  sample_points = c("1", "25", "80"),
  weighting_scheme = c("lumped", "iFLS", "HAiFLO"),
  loi_numeric_stats = c("mean", "sd")
)

attributes
#> # A tibble: 3 × 29
#>   link_id site_id slope_lumped_mean slope_lumped_sd LC_1_lumped_prop
#>   <chr>   <chr>               <dbl>           <dbl>            <dbl>
#> 1 14.2    1                    2.95            1.47            0.302
#> 2 89.1    25                   3.51            2.23            0.470
#> 3 46.1    80                   2.38            1.33            0.281
#> # ℹ 24 more variables: LC_2_lumped_prop <dbl>, LC_3_lumped_prop <dbl>,
#> #   LC_4_lumped_prop <dbl>, LC_5_lumped_prop <dbl>, LC_6_lumped_prop <dbl>,
#> #   LC_7_lumped_prop <dbl>, slope_iFLS_mean <dbl>, slope_iFLS_sd <dbl>,
#> #   LC_1_iFLS_prop <dbl>, LC_2_iFLS_prop <dbl>, LC_3_iFLS_prop <dbl>,
#> #   LC_4_iFLS_prop <dbl>, LC_5_iFLS_prop <dbl>, LC_6_iFLS_prop <dbl>,
#> #   LC_7_iFLS_prop <dbl>, slope_HAiFLO_mean <dbl>, slope_HAiFLO_sd <dbl>,
#> #   LC_1_HAiFLO_prop <dbl>, LC_2_HAiFLO_prop <dbl>, LC_3_HAiFLO_prop <dbl>, …
# }
```
