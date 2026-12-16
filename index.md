# ihydro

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

[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
builds the stream network of a DEM in one call, and writes everything to
a single GeoPackage. Here with the example data of the package: a DEM,
mapped streams to burn into it, and sampling sites.

``` r

library(ihydro)

hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "hydrology.gpkg"),
  burn_streams = ex_data("streams.shp"),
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
#> <ihydro> C:\Users\PATRIC~1.SCH\AppData\Local\Temp\RtmpstkC4N\hydrology.gpkg
#>   hydro (13):        dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (7 more)
#>   sample_points (2): original_points, snapped_points
#>   flow_path (2):     ds_flowpaths, us_flowpaths
#>   meta (5):          flowdir_settings, ihydro_versions, site_id_col, unnest_catchment, DEM_Extent
#> See summary() for an overview, and read_ihydro() to read a layer.
```

[`summary()`](https://rdrr.io/r/base/summary.html) gives the size of the
network and the steps of the workflow that have been run:

``` r

summary(hydro)
#> <ihydro> C:\Users\PATRIC~1.SCH\AppData\Local\Temp\RtmpstkC4N\hydrology.gpkg (4.9 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins, flow paths
#> Stream network
#>   Links              272
#>   Outlets            22
#>   Stream cells       5,538
#>   Stream length      195.1 km
#>   Subbasin area      193.37 km2
#>   Sampling points    58 (site_id)
```

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) maps it:

``` r

plot(hydro)
```

![Map of the example stream network: subbasin outlines, streams and
sampling points over the
elevation.](reference/figures/README-plot-1.png)

From here:

| To | Use |
|----|----|
| delineate the catchment of any reach or site | [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md) |
| summarise the landscape upstream of them, lumped or weighted by flow distance | [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md), [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md), [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md) |
| measure the distances between them along the streams | [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md), [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md) |
| group neighbouring sites for spatial cross-validation | [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md), [`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md) |
| use what was measured at nearby sites as a predictor | [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md), [`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md) |
| fit a spatial stream network model | [`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md) |

## Documentation

See the [package website](https://p-schaefer.github.io/ihydro/), and
start with [Get
started](https://p-schaefer.github.io/ihydro/articles/ihydro.html).
