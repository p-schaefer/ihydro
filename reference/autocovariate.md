# Summarise a response at nearby reaches (an autocovariate)

For each target reach, computes the distance-weighted mean of a response
observed at *other* reaches, with nearer reaches counting more. Used as
a predictor, such an autocovariate (Augustin et al. 1996) lets a model
account for spatial autocorrelation along the stream network: a reach
tends to resemble the reaches near it.

Distances are measured along the streams (from
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md))
or in a straight line. Nothing is written to the GeoPackage.

## Usage

``` r
autocovariate(
  input,
  data,
  response,
  weights = NULL,
  id_col = NULL,
  sample_points = NULL,
  link_id = NULL,
  distance = c("stream", "euclidean"),
  flow_connected = FALSE,
  direction = c("both", "upstream", "downstream"),
  kernel = c("exponential", "gaussian", "inverse"),
  range = NULL,
  max_distance = Inf,
  prior = NULL,
  prior_weight = 1,
  include_self = FALSE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md),
  normally with pairwise distances
  ([`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md);
  see Details).

- data:

  A data frame (or `sf` or `SpatVector` object) of observations: one row
  per observation, several rows per reach allowed. Rows with a missing
  response or ID are left out.

- response:

  Character. The column of `data` with the response: numeric or logical.

- weights:

  Character, or `NULL` (default) for a weight of 1. A column of `data`
  with the weight of each observation, e.g. the number of surveys behind
  a row.

- id_col:

  Character, or `NULL` (default). The column of `data` that says which
  reach a row belongs to: `"link_id"`, or a column of site IDs (values
  of the `site_id_col` given to
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)).
  With `NULL`, the site ID column of `input` if `data` has it, otherwise
  `link_id`.

- sample_points:

  Character vector of site IDs to compute the autocovariate for, or
  `NULL` (default).

- link_id:

  Character vector of link IDs to compute it for, or `NULL` (default).
  With both `NULL`, the targets are the reaches in `data`.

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

## Value

A tibble with one row per target reach, in the order of the targets:

- `link_id`, and the site ID column of `input` if it has one;

- `autocovariate`: the autocovariate \\A_i\\;

- `n_neighbours`: the number of reaches with observations that entered
  it;

- `neighbour_weight`: their total weight (the first term of the
  denominator above): how much information is behind the value, in
  observations at distance 0.

The prior is in the attribute `"prior"`.

## Details

### What is computed

With \\y_s\\ the response of observation \\s\\ (a row of `data`),
\\w_s\\ its weight (1, or its value in the `weights` column),
\\d\_{ij}\\ the distance between target reach \\i\\ and the reach \\j\\
the observation was made at, and \\k()\\ the kernel, the autocovariate
of reach \\i\\ is

\$\$A_i = \frac{\sum\_{j \ne i} k(d\_{ij}) \sum\_{s \in j} w_s y_s + m
\mu}{\sum\_{j \ne i} k(d\_{ij}) \sum\_{s \in j} w_s + m}\$\$

where the sums are over the reaches within `max_distance` of reach
\\i\\, \\\mu\\ is the `prior` and \\m\\ the `prior_weight`.

- **A reach's own observations are left out** (`include_self = FALSE`),
  so that the response of a reach does not predict itself.

- **Each observation counts**: a reach with five surveys weighs five
  times as much as a reach with one at the same distance. To count each
  reach once, give `data` one row per reach (with its mean response).

- **The prior** is the value of a reach with nothing near it. By default
  it is the mean, over the reaches in `data`, of the mean response of
  each reach. With `prior_weight = 1` it weighs as much as one
  observation at distance 0: a single distant observation barely moves
  the autocovariate from the prior, several near ones that agree move it
  most of the way to their value. With `prior_weight = 0` there is no
  prior, and a target with no observations in reach is `NA`.

For a presence/absence response (0 or 1), the autocovariate is the share
of nearby surveys with a presence, between 0 and 1. For a response
already summarised by reach (e.g. the share of surveys with a presence),
give the number of surveys as `weights`.

### Kernels

With `range` \\r\\: `"exponential"` is \\\exp(-d / r)\\, `"gaussian"` is
\\\exp(-(d / r)^2)\\, and `"inverse"` is \\1 / (1 + d / r)\\. A function
is called with a numeric vector of distances and must return weights
that are not negative, e.g. `function(d) as.numeric(d <= 5000)` for an
unweighted mean of everything within 5 km.

### Distances and neighbours

Three arguments say how far apart two reaches are, and which reaches are
neighbours at all:

- `distance`: `"stream"` is the distance along the streams, from
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  (measured between the points its `position` argument chose);
  `"euclidean"` is the straight-line distance between the downstream
  ends of the reaches (the snapped sampling point, for a reach that ends
  at one).

- `flow_connected`: with `FALSE`, any reach is a neighbour: for
  `"stream"`, any reach of the same network (one that flows into the
  target, that the target flows into, or on a branch that meets it
  downstream), and for `"euclidean"`, any reach at all. With `TRUE`,
  only reaches that water flows between: those upstream or downstream of
  the target.

- `direction`: `"upstream"` keeps only the reaches upstream of the
  target (their water passes it), and `"downstream"` only those
  downstream of it. Both are flow-connected by definition, so
  `flow_connected` is then taken as `TRUE`.

Unless `distance = "euclidean"` with all reaches as neighbours, the
pairwise distances of
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
are needed, which also say which reaches are flow-connected. By default
it computes them from the reaches with a sampling point only, which
covers targets and observations at sampling points; for other target
reaches, rerun it with `pwise_all_links = TRUE`.

### Cross-validation and prediction

The autocovariate is built from the response, so it must be computed
from the data a model is allowed to see. Give the training observations
as `data` and all reaches as targets: training reaches get a value from
the other training reaches, held-out reaches from the training reaches,
and no held-out response is used. Inside cross-validation, do this again
in every fold.
[`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
does this for you in a tidymodels recipe. To predict at unsampled
reaches, give all observations as `data` and the reaches as `link_id`.

An autocovariate can take over part of the effect of predictors that are
themselves spatially structured, and bias their coefficients (Dormann et
al. 2007). For models that estimate the spatial covariance instead, see
[`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md).

## References

Augustin, N. H., Mugglestone, M. A. and Buckland, S. T. (1996). An
autologistic model for the spatial distribution of wildlife. *Journal of
Applied Ecology* 33, 339-347.

Dormann, C. F., McPherson, J. M., Araujo, M. B., et al. (2007). Methods
to account for spatial autocorrelation in the analysis of species
distributional data: a review. *Ecography* 30, 609-628.

## See also

[`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
to compute it inside a tidymodels recipe, so that cross-validation folds
cannot leak;
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
for the distances, and
[`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
for spatial stream network models.
[`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md)
has a worked example.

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

# A response measured at the sampling sites (the site that did not snap
# is not in the network)
sites <- as.data.frame(ex_data("sites_nc.shp"))
sites <- sites[sites$site_id != 30, ]
head(sites[, c("site_id", "value")])
#>   site_id value
#> 1       1     1
#> 2       4     1
#> 3       5     1
#> 4       7     1
#> 5       8     1
#> 6      11     2

# What was measured at the other sites nearby, along the streams: weights
# fall to 37% at 2 km, and sites more than 10 km away do not count
nearby <- autocovariate(
  hydro,
  data = sites,
  response = "value",
  range = 2000,
  max_distance = 10000
)
nearby
#> # A tibble: 59 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 12.3    41               5.54           18            0.791
#>  2 20.2    1                2.64           12            1.86 
#>  3 207.1   62               4.55           27            2.83 
#>  4 24.2    26               4.14           23            2.20 
#>  5 23.2    32               4.29           22            2.04 
#>  6 20.1    4                2.40           16            3.31 
#>  7 12.2    43               6.05           23            1.81 
#>  8 203.1   63               4.52           33            4.07 
#>  9 29.1    7                2.39           16            3.41 
#> 10 29.2    5                2.49           13            2.55 
#> # ℹ 49 more rows

# Only sites that water flows to or from, not those on other branches
autocovariate(
  hydro,
  data = sites,
  response = "value",
  range = 2000,
  flow_connected = TRUE
)
#> # A tibble: 59 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 12.3    41               5.53            5            0.619
#>  2 20.2    1                2.88           14            1.07 
#>  3 207.1   62               5.52            8            1.14 
#>  4 24.2    26               5.15           12            1.23 
#>  5 23.2    32               4.30           11            1.35 
#>  6 20.1    4                2.62           14            1.67 
#>  7 12.2    43               6.21            5            1.22 
#>  8 203.1   63               5.81            8            1.42 
#>  9 29.1    7                2.50           14            1.91 
#> 10 29.2    5                2.61           14            1.53 
#> # ℹ 49 more rows

# Only what was measured upstream of each site
autocovariate(
  hydro,
  data = sites,
  response = "value",
  range = 2000,
  direction = "upstream"
)
#> # A tibble: 59 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 12.3    41               4.47            0            0    
#>  2 20.2    1                4.47            0            0    
#>  3 207.1   62               4.47            0            0    
#>  4 24.2    26               4.47            0            0    
#>  5 23.2    32               4.47            0            0    
#>  6 20.1    4                3.33            1            0.490
#>  7 12.2    43               5.34            1            0.327
#>  8 203.1   63               5.86            1            0.645
#>  9 29.1    7                3.06            1            0.690
#> 10 29.2    5                4.47            0            0    
#> # ℹ 49 more rows

# In a straight line, with the unweighted mean of everything within 3 km
autocovariate(
  hydro,
  data = sites,
  response = "value",
  distance = "euclidean",
  kernel = function(d) as.numeric(d <= 3000)
)
#> # A tibble: 59 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 12.3    41               4.27           12               12
#>  2 20.2    1                2.75            5                5
#>  3 207.1   62               4.32           16               16
#>  4 24.2    26               2.96           11               11
#>  5 23.2    32               4.50           14               14
#>  6 20.1    4                3.27            8                8
#>  7 12.2    43               4.63           14               14
#>  8 203.1   63               4.15           16               16
#>  9 29.1    7                3.27            8                8
#> 10 29.2    5                3.31            7                7
#> # ℹ 49 more rows

# For a model: from the training sites only, for all sites. The held-out
# sites get a value, but their own response is never used.
training <- sites[1:40, ]
autocovariate(
  hydro,
  data = training,
  response = "value",
  range = 2000,
  sample_points = sites$site_id
)
#> # A tibble: 59 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 12.3    41               5.60           39            0.809
#>  2 20.2    1                2.69           39            1.88 
#>  3 207.1   62               4.46           40            1.89 
#>  4 24.2    26               4.18           39            2.18 
#>  5 23.2    32               4.32           39            1.91 
#>  6 20.1    4                2.44           39            3.33 
#>  7 12.2    43               6.13           39            1.80 
#>  8 203.1   63               4.44           40            2.93 
#>  9 29.1    7                2.43           39            3.43 
#> 10 29.2    5                2.53           39            2.58 
#> # ℹ 49 more rows
```
