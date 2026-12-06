# Matrices of distance or dissimilarity between reaches

Turns the pairwise tables of
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
into square matrices between reaches: one matrix for each stream
network, as in spatial stream network (SSN) models. Use them to group
sites for spatial cross-validation, or wherever a distance matrix is
asked for (clustering, ordination, Mantel tests).

Reaches of different networks (that do not drain to a common outlet on
the DEM) have no distance along the streams, so they are never in one
matrix.
[`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md)
puts the matrices of all networks into one, with a value of your choice
between networks.

## Usage

``` r
pairwise_matrix(
  input,
  sample_points = NULL,
  link_id = NULL,
  all_reaches = FALSE,
  measure = c("stream", "flow_connected", "euclidean", "shared_catchment", "tail_up"),
  range = NULL,
  by_network = TRUE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md),
  with pairwise distances
  ([`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md))
  unless `measure = "euclidean"`.

- sample_points:

  Character vector of site IDs, or `NULL` (default).

- link_id:

  Character vector of link IDs, or `NULL` (default). With both `NULL`,
  the reaches are those with a sampling point (or all, with
  `all_reaches = TRUE`).

- all_reaches:

  Logical. If `TRUE`, the matrices are between all reaches of the
  network. Default `FALSE`.

- measure:

  Character. `"stream"` (default), `"flow_connected"`, `"euclidean"`,
  `"shared_catchment"` or `"tail_up"`. See Details.

- range:

  Numeric. The distance scale of `measure = "tail_up"`, in the units of
  the distances. Not used by the other measures.

- by_network:

  Logical. If `TRUE` (default), one matrix per network. `FALSE` gives a
  single matrix of all reaches, and is possible for
  `measure = "euclidean"` only: the other measures do not exist between
  networks (see
  [`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md)).

## Value

A named list of square numeric matrices, one for each network that has a
reach asked for, in the order the networks first appear. The name of a
matrix is the `link_id` of the outlet of its network (the reach without
a downstream reach), and its row and column names are the `link_id`s of
the reaches, in the order asked for. A network with a single reach has a
1 x 1 matrix. With `by_network = FALSE`, one matrix.

## Details

### Measures

Every measure is a dissimilarity: 0 on the diagonal, and larger for
reaches that are less alike.

- `"stream"`: the distance along the streams, whether one reach flows
  into the other or they are on branches that meet downstream.

- `"flow_connected"`: the same distance for pairs where one reach is
  upstream of the other, and `NA` for pairs on different branches.

- `"euclidean"`: the straight-line distance between the downstream ends
  of the reaches (the snapped sampling point, for a reach that ends at
  one).

- `"shared_catchment"`: 1 minus the proportion of catchment the two
  reaches share (the catchment area of the upstream reach as a
  proportion of that of the downstream reach). It is 1 for pairs on
  different branches, which share no catchment. `1 - m` gives the
  proportions back.

- `"tail_up"`: 1 minus \\\sqrt{s} \exp(-d / r)\\, with \\s\\ the shared
  proportion of catchment, \\d\\ the distance along the streams and
  \\r\\ the `range`. This is the weight two flow-connected sites have in
  an exponential tail-up model of a spatial stream network (Ver Hoef and
  Peterson 2010): sites are alike when they are close *and* most of the
  water of the lower one has passed the upper one. It is 1 for pairs on
  different branches.

Distances are in the units of the CRS of the DEM (normally meters), and
are measured between the points the `position` argument of
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
chose.

### Reaches

By default the matrices are between the reaches that end at a sampling
point, which is what
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
computes distances for by default. For other reaches (`link_id`, or
`all_reaches = TRUE`), it must have been run with
`pwise_all_links = TRUE`, unless the measure is `"euclidean"`. A matrix
between \\n\\ reaches holds \\n^2\\ numbers: 10,000 reaches of one
network need about 800 MB.

### Spatial cross-validation

Sites near each other on the network are alike, so a model tested on
sites that sit among its training sites looks better than it will be
where there are no data. Folds of neighbouring sites test the second
case: cluster the sites on their distances, and keep each cluster
together in one fold (e.g. with
[`rsample::group_vfold_cv()`](https://rsample.tidymodels.org/reference/group_vfold_cv.html)).
See the examples.

## References

Ver Hoef, J. M. and Peterson, E. E. (2010). A moving average approach
for spatial statistical models of stream networks. *Journal of the
American Statistical Association* 105, 6-18.

## See also

[`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md)
for one matrix of all networks;
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
for the tables the matrices are read from;
[`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
for a predictor made from the same distances, and
[`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
for spatial stream network models.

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

# Distances along the streams between the sampled reaches: one matrix for
# each network, named after the outlet of the network
distances <- pairwise_matrix(hydro)
sapply(distances, dim)
#>      200 123
#> [1,]  44  15
#> [2,]  44  15
round(distances[[1]][1:4, 1:4])
#>        12.3  20.2 207.1  24.2
#> 12.3      0 23131 15062 19693
#> 20.2  23131     0 12694  6306
#> 207.1 15062 12694     0  9256
#> 24.2  19693  6306  9256     0

# Between flow-connected sites only: NA for sites on different branches.
# Shown for one site and some of the sites up- or downstream of it
flow_connected <- pairwise_matrix(hydro, measure = "flow_connected")[[1]]
along_the_flow <- head(which(!is.na(flow_connected[1, ])), 5)
round(flow_connected[along_the_flow, along_the_flow])
#>       12.3 12.2 12.1 197.1 200.1
#> 12.3     0 2235 3611  4927  9625
#> 12.2  2235    0 1376  2692  7391
#> 12.1  3611 1376    0  1316  6014
#> 197.1 4927 2692 1316     0  4698
#> 200.1 9625 7391 6014  4698     0

# The share of catchment that two sites do not have in common: 1 on
# different branches
shared <- pairwise_matrix(hydro, measure = "shared_catchment")[[1]]
round(shared[along_the_flow, along_the_flow], 2)
#>       12.3 12.2 12.1 197.1 200.1
#> 12.3  0.00 0.69 0.77  0.83  0.98
#> 12.2  0.69 0.00 0.26  0.47  0.94
#> 12.1  0.77 0.26 0.00  0.28  0.92
#> 197.1 0.83 0.47 0.28  0.00  0.90
#> 200.1 0.98 0.94 0.92  0.90  0.00

# Groups of neighbouring sites, for spatial cross-validation. Sites of
# different networks have no distance along the streams: here they are
# put twice as far apart as any two sites of one network, so that a
# group never spans two networks.
far_apart <- 2 * max(unlist(distances))
all_sites <- combine_networks(distances, between = far_apart)
groups <- cutree(hclust(as.dist(all_sites)), k = 5)
table(groups)
#> groups
#>  1  2  3  4  5 
#> 19  9 16  5 10 

# Each group is then kept together in one fold, e.g. with
# rsample::group_vfold_cv(data, group = group), after
# data$group <- groups[data$link_id]
```
