# Autocovariate of a response, as a recipe step

`step_autocovariate()` adds to a
[tidymodels](https://www.tidymodels.org/) recipe a step that computes
[`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md):
for each row, the distance-weighted mean of a response at the *other*
reaches near its reach.

An autocovariate is built from the response, so held-out observations
must not enter it. As a recipe step it cannot leak: the observations are
taken from the data the recipe is prepared on (the analysis set of a
cross-validation fold, or the training set), and that is all it ever
uses.

## Usage

``` r
step_autocovariate(
  recipe,
  ...,
  input,
  id_col = NULL,
  weights = NULL,
  distance = c("stream", "euclidean"),
  flow_connected = FALSE,
  direction = c("both", "upstream", "downstream"),
  kernel = c("exponential", "gaussian", "inverse"),
  range = NULL,
  max_distance = Inf,
  prior = NULL,
  prior_weight = 1,
  include_self = FALSE,
  prefix = NULL,
  role = "predictor",
  trained = FALSE,
  donors = NULL,
  skip = FALSE,
  id = recipes::rand_id("autocovariate")
)
```

## Arguments

- recipe:

  A recipe.

- ...:

  The response to summarise: one or more selectors (see
  [recipes::selections](https://recipes.tidymodels.org/reference/selections.html)),
  usually the outcome, e.g. `value` or
  [`recipes::all_outcomes()`](https://recipes.tidymodels.org/reference/has_role.html).
  Numeric or logical columns.

- input:

  An `ihydro` object with pairwise distances, as for
  [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md).
  The step keeps its path, and reads the distances when it is baked.

- id_col:

  Character, or `NULL` (default). The column that says which reach a row
  belongs to, as for
  [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md):
  `"link_id"`, or a column of site IDs. With `NULL`, the site ID column
  of `input` if the data has it, otherwise `link_id`.

- weights:

  Character, or `NULL` (default). A column of the training data with the
  weight of each observation.

- distance:

  Character. How distance is measured: `"stream"` (default; along the
  streams) or `"euclidean"` (in a straight line).

- flow_connected:

  Logical. If `TRUE`, only reaches upstream or downstream of a target
  are its neighbours. If `FALSE` (default), reaches on other branches
  are too.

- direction:

  Character. `"both"` (default), or `"upstream"` or `"downstream"` for
  the flow-connected reaches on that side of the target only.

- kernel:

  Character or function. How the weight of a neighbour falls with
  distance: `"exponential"` (default), `"gaussian"`, `"inverse"`, or a
  function of distance. See Details.

- range:

  Numeric. The distance scale of the kernel, in the units of the
  distances (those of the CRS of the DEM, normally meters). Needed
  unless `kernel` is a function.

- max_distance:

  Numeric. Reaches further than this are not neighbours. Default `Inf`.

- prior:

  Numeric, or `NULL` (default) for the mean of the reach means in
  `data`. The value the autocovariate is shrunk towards.

- prior_weight:

  Numeric, 0 or more. The weight of `prior`, in the units of `weights`.
  Default 1 (one observation).

- include_self:

  Logical. If `TRUE`, the observations of a target reach itself count
  too, at distance 0. Default `FALSE`.

- prefix:

  Character, or `NULL` (default) for a prefix that names the neighbours
  (see Details). The start of the names of the new columns.

- role:

  The role of the new columns. Default `"predictor"`.

- trained, donors, skip, id:

  Arguments of every recipe step: whether the step has been prepared,
  what [`prep()`](https://recipes.tidymodels.org/reference/prep.html)
  kept, whether to skip the step when baking new data, and a unique ID.
  Leave them as they are.

## Value

The recipe, with the step added.

## Details

- [`prep()`](https://recipes.tidymodels.org/reference/prep.html) keeps,
  for each reach of the training data, the total weight and the weighted
  sum of the response, and the prior (the mean of the reach means,
  unless `prior` is given).

- [`bake()`](https://recipes.tidymodels.org/reference/bake.html)
  computes the autocovariate of the reach of each row from what
  [`prep()`](https://recipes.tidymodels.org/reference/prep.html) kept.
  The response column of the data being baked is not read, and does not
  need to exist, so the step also works when predicting.

A row of the training data gets its value from the other reaches of the
training data (its own reach is left out, see `include_self`), and a row
of new data from the reaches of the training data. With
`rsample`/`tune`, where the recipe is prepared again in every fold, each
fold's autocovariate comes from that fold's analysis set only.

The column that identifies the reach (`id_col`) must be in the data
given to the recipe, but should not be a predictor: give it another
role, e.g. `recipes::update_role(link_id, new_role = "id")`. New data
needs it too. A row whose reach is not in the stream network gets `NA`.

The new columns are named `<prefix>_<response>`. Several steps with
different neighbours (e.g. upstream and downstream) get different
default prefixes: `autocov`, `autocov_connected`, `autocov_upstream`,
`autocov_downstream`, with `_euclidean` added for straight-line
distances. Two steps that differ in `range` or `kernel` only need a
`prefix` each.

See
[`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
for what is computed, the kernels, and which reaches are neighbours.

## See also

[`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md),
which this step calls. The article [Predictive modelling with random
forests](https://p-schaefer.github.io/ihydro/articles/modelling.html)
uses upstream and downstream autocovariates in a random forest.

## Examples

``` r
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = tempfile(fileext = ".gpkg"),
  threshold = 500L,
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250, # one site is further than this from a stream,
  break_on_noSnap = FALSE, # and is dropped with a warning
  pwise_dist = TRUE
)
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: GDAL Message 6: driver GPKG does not support creation option COMPRESS
#> Warning: GDAL Message 6: driver GPKG does not support creation option TILED
#> Warning: GDAL Message 6: driver GPKG does not support creation option BAND_COUNT
#> Warning: Could not snap: 30
sites <- as.data.frame(ex_data("sites_nc.shp"))[, c("site_id", "value")]
sites <- sites[sites$site_id != 30, ]
training <- sites[1:40, ]
held_out <- sites[41:58, ]

suppressPackageStartupMessages(library(recipes))
rec <- recipe(value ~ ., data = training) |>
  update_role(site_id, new_role = "id") |>
  # what was measured upstream, and downstream, of each site
  step_autocovariate(value, input = hydro, range = 2000, direction = "upstream") |>
  step_autocovariate(value, input = hydro, range = 2000, direction = "downstream")

# Prepared on the training sites: their autocovariates, each from the
# other training sites
prepared <- prep(rec, training = training)
bake(prepared, new_data = NULL)
#> # A tibble: 40 × 4
#>    site_id value autocov_upstream_value autocov_downstream_value
#>    <chr>   <dbl>                  <dbl>                    <dbl>
#>  1 1           1                   4.58                     2.93
#>  2 4           1                   3.40                     3.03
#>  3 5           1                   4.58                     2.65
#>  4 7           1                   3.12                     3.01
#>  5 8           1                   2.08                     3.89
#>  6 11          2                   2.74                     4.10
#>  7 12          3                   4.47                     4.64
#>  8 15          4                   4.32                     4.97
#>  9 16          5                   4.28                     5.06
#> 10 17          5                   4.04                     5.22
#> # ℹ 30 more rows

# The held-out sites, from the training sites. Their own response is not
# used: it can be left out
bake(prepared, new_data = held_out[, "site_id", drop = FALSE])
#> # A tibble: 18 × 3
#>    site_id autocov_upstream_value autocov_downstream_value
#>    <chr>                    <dbl>                    <dbl>
#>  1 61                        3.28                     6.02
#>  2 62                        4.58                     4.95
#>  3 63                        4.58                     5.06
#>  4 66                        4.58                     5.15
#>  5 67                        4.58                     4.58
#>  6 69                        4.58                     4.58
#>  7 70                        4.58                     4.58
#>  8 71                        4.58                     4.58
#>  9 72                        4.58                     4.58
#> 10 73                        4.58                     4.58
#> 11 74                        4.58                     4.58
#> 12 76                        4.58                     4.58
#> 13 77                        4.58                     4.58
#> 14 78                        4.58                     4.58
#> 15 79                        4.58                     4.58
#> 16 80                        4.58                     4.58
#> 17 81                        4.58                     4.58
#> 18 84                        4.58                     4.58
```
