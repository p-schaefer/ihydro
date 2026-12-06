
<!-- README.md is generated from README.Rmd. Please edit that file -->

# ihydro <img src="man/figures/logo.png" align="right" width="200"/>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
<!-- badges: end -->

**ihydro** builds attributed stream networks, catchments, in-stream
distances and lumped or inverse-distance weighted landscape summaries
from a DEM, for studies that relate the landscape to responses measured
in streams. It also helps to account for spatial autocorrelation along
the network, with distance matrices, autocovariates and spatial stream
network models.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("p-schaefer/ihydro")

# ihydro uses WhiteboxTools; install its binary once
whitebox::install_whitebox()
```

## A first look

`process_hydrology()` builds the stream network of a DEM in one call,
and writes everything to a single GeoPackage. Here with the example data
of the package: a DEM, mapped streams to burn into it, and sampling
sites.

``` r
library(ihydro)

hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "hydrology.gpkg"),
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  threshold = 500L, # streams start where 500 cells drain to a cell
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE,
  verbose = FALSE
)
```

The object returned stands for the GeoPackage. Printing it lists the
layers it holds:

``` r
hydro
#> <ihydro> <tempdir>\hydrology.gpkg
#>   hydro (13):        dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (7 more)
#>   sample_points (2): original_points, snapped_points
#>   flow_path (2):     ds_flowpaths, us_flowpaths
#>   meta (3):          site_id_col, unnest_catchment, DEM_Extent
#> See summary() for an overview, and read_ihydro() to read a layer.
```

`summary()` gives the size of the network and the steps of the workflow
that have been run:

``` r
summary(hydro)
#> <ihydro> <tempdir>\hydrology.gpkg (5.0 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins, flow paths
#> Stream network
#>   Links              273
#>   Outlets            22
#>   Stream cells       5,560
#>   Stream length      197.5 km
#>   Subbasin area      193.79 km2
#>   Sampling points    59 (site_id)
```

`plot()` maps it:

``` r
plot(hydro)
```

<img src="man/figures/README-plot-1.png" alt="Map of the example stream network: subbasin outlines, streams and sampling points over the elevation." width="100%" />

From here:

| To                                                                            | Use                                                    |
|-------------------------------------------------------------------------------|--------------------------------------------------------|
| delineate the catchment of any reach or site                                  | `get_catchment()`                                      |
| summarise the landscape upstream of them, lumped or weighted by flow distance | `process_loi()`, `prep_weights()`, `fasttrib_points()` |
| measure the distances between them along the streams                          | `generate_pdist()`, `pairwise_matrix()`                |
| group neighbouring sites for spatial cross-validation                         | `pairwise_matrix()`, `combine_networks()`              |
| use what was measured at nearby sites as a predictor                          | `autocovariate()`, `step_autocovariate()`              |
| fit a spatial stream network model                                            | `ihydro_to_ssn()`                                      |

## Documentation

See the [package website](https://p-schaefer.github.io/ihydro/), and
start with [Get
started](https://p-schaefer.github.io/ihydro/articles/ihydro.html).
