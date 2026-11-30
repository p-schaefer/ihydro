ihydro: Integrated hydrology tools for environmental science
================

- [ihydro](#ihydro)
  - [1 Introduction](#1-introduction)
  - [2 System setup and installation](#2-system-setup-and-installation)
  - [3 Prepare DEM and Sampling Points for
    analysis](#3-prepare-dem-and-sampling-points-for-analysis)
    - [3.1 Generate toy terrain dataset and sampling
      points](#31-generate-toy-terrain-dataset-and-sampling-points)
    - [3.2 Generate flow direction/accumulation geospatial analysis
      products with
      `process_flowdir()`](#32-generate-flow-directionaccumulation-geospatial-analysis-products-with-process_flowdir)
    - [3.3 Generate vector geospatial analysis products with
      `generate_vectors()`](#33-generate-vector-geospatial-analysis-products-with-generate_vectors)
    - [3.4 Create lookup tables of flow-directions with
      `trace_flowpaths()`](#34-create-lookup-tables-of-flow-directions-with-trace_flowpaths)
    - [3.5 Generate complete upstream catchment areas with
      `get_catchment()`](#35-generate-complete-upstream-catchment-areas-with-get_catchment)
    - [3.6 Generate entire hydrology workflow in one
      step.](#36-generate-entire-hydrology-workflow-in-one-step)
  - [4 Examining Pairwise Instream
    Distances](#4-examining-pairwise-instream-distances)
  - [5 Process layers of interest](#5-process-layers-of-interest)
    - [5.1 Separate from hydrology
      products](#51-separate-from-hydrology-products)
    - [5.2 Together with hydrology
      products](#52-together-with-hydrology-products)
  - [6 Calculate (weighted) spatial
    summaries:](#6-calculate-weighted-spatial-summaries)
    - [6.1 At specific sampling points](#61-at-specific-sampling-points)
    - [6.2 At all sampled points](#62-at-all-sampled-points)
    - [6.3 Across entire study area
      `fasttrib_points()`](#63-across-entire-study-area-fasttrib_points)
  - [7 Example Modelling](#7-example-modelling)
    - [7.1 Train a Random Forest Model](#71-train-a-random-forest-model)
    - [7.2 Spatial stream network model with
      SSN2](#72-spatial-stream-network-model-with-ssn2)
  - [8 References](#8-references)

<!-- README.md is generated from README.Rmd. Please edit that file -->

# ihydro

<img src="man/figures/logo.png" align="right" width="280"/>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

<!-- badges: end -->

## 1 Introduction

Aquatic environmental scientists are often interested in relating
landscape features to observed responses (e.g., fish size, water
temperature, invertebrate community composition, etc.) in streams,
rivers and lakes. The computational workflow for conducting these
investigations is complex. Simply describing how water flows and
accumulates across the landscape can be a challenge itself, but for
aquatic scientists it is only the first step. The stream network must
then be extracted from the landscape, and reaches (a.k.a. segments;
i.e., stretches of river between two confluences) identified and given
unique identifiers. These reaches must then be attributed to be
informative (e.g., slope, stream order, upstream channel length, etc.);
and upstream-downstream connectivity between reaches established.

Typically, observed responses are measured at discrete sampling
locations along the stream network. If the location information is to be
preserved (i.e., if samples are upstream and downstream of a particular
effluent outflow), they must be incorporated into the network. This is
done by splitting stream lines and catchments at these points.

Once that is done, landscape features of interest (e.g., land-cover,
geology, climate, etc.) must be related to the reach (or sampling
points). This alone can be complex as the spatial configuration of these
factors relative to flow direction and accumulation can be important
(Peterson ***et al.***, 2011). The ***ihydro*** package calculates these
attributes with the inverse-distance weighting schemes of
***hydroweight*** (Kielstra ***et al.*** 2021), and its weighting layers
equal those of ***hydroweight***.

The complexity of this workflow can be a rate limiting step in the
scope, content, quality, and applicability of investigations by aquatic
environmental scientists. The ***ihydro*** package offers tools and
workflows to simplify these complex steps. It is capable of handling all
above computation steps, leaving researchers the task of identifying
layers of interest and modeling with (potentially) large numbers of
predictors.

The ***ihydro*** package also implements descriptions of spatial
autocorrelation among sites. Due to the linear nature of flow in streams
and rivers, autocorrelation tends to be asymmetric, with sites generally
more similar when they are flow connected, than not flow connected.
***ihydro*** produces tables that can be transformed into an asymmetric
matrices that describes the relationships between sampling points based
on instream distances and/or the proportions shared catchments.
Proportion of shared upstream catchment (rather than in-stream distance)
are a more relevant measure of spatial autocorrelation in streams
because it accounts for differences in catchment areas between points,
as well as spatial proximity. For example, if water chemistry samples
are taken from a large 6th order stream, and a upstream small 1st order
tributary we would expect the small tributary to have only a small
impact on the larger stream (despite its close physical proximity).
Hence, autocorrelation should be low because the tributary does not
contribute much flow to the larger stream. Using in-stream distances
alone may misrepresent this pattern.

***ihydro*** stores its geospatial products in a geopackage file for
ease of retrieval and extraction in external software (i.e. QGIS). Many
***ihydro*** functions can be run in parallel for increased speed (if
enough memory is available). The functions are also quick at removing
internal intermediate files to keep hard drives from filling up too
fast.

[Back to top](#1-introduction)

## 2 System setup and installation

***ihydro*** is installed from GitHub:

``` r
# install.packages("remotes")
remotes::install_github("p-schaefer/ihydro")
```

*WhiteboxTools* and *whitebox* are required for ***ihydro***. See
[whiteboxR](https://github.com/giswqs/whiteboxR) or below for
installation.

``` r
## Follow instructions for whitebox installation accordingly
## devtools::install_github("giswqs/whiteboxR") # For development version
## whitebox is now available on CRAN
# install.packages("whitebox")

library(whitebox)

if (F) {
  install_whitebox()
  # Possible warning message:
  # ------------------------------------------------------------------------
  # Could not find WhiteboxTools!
  # ------------------------------------------------------------------------
  #
  # Your next step is to download and install the WhiteboxTools binary:
  #     > whitebox::install_whitebox()
  #
  # If you have WhiteboxTools installed already run `wbt_init(exe_path=...)`':
  #    > wbt_init(exe_path='/home/user/path/to/whitebox_tools')
  #
  # For whitebox package documentation, ask for help:
  #    > ??whitebox
  #
  # For more information visit https://giswqs.github.io/whiteboxR/
  #
  # ------------------------------------------------------------------------
}
```

[Back to top](#1-introduction)

## 3 Prepare DEM and Sampling Points for analysis

### 3.1 Generate toy terrain dataset and sampling points

Begin by bringing in the digital elevation model.

``` r
## Load libraries
# remotes::install_github("p-schaefer/ihydro")
library(ihydro)
library(tmap)
library(furrr)
library(whitebox)
library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(purrr)

tmap_options(component.autoscale = FALSE)

# Many function in 'ihydro' can be run in parallel internally.

# Parallelization is done through the future package, so all parallel backends
# should be supported i.e.,:
plan(multisession(workers = 4))

## Generate ex_loc as a temporary directory
ex_loc <- tempdir()

## Use example data provided by ihydro
toy_dem <- ex_data("elev_ned_30m.tif")
sites <- ex_data("sites_nc.shp")

## copy to ex_loc if needed by your workflow
terra::writeRaster(toy_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)
terra::writeVector(sites, file.path(ex_loc, "sites.shp"), overwrite = TRUE)

plot(toy_dem, main = "Elevation")
```

<img src="man/figures/README-unnamed-chunk-4-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

### 3.2 Generate flow direction/accumulation geospatial analysis products with `process_flowdir()`

The DEM must be processed in a way to remove depressions. Whitebox
offers methods for breaching and filling DEMs to remove depressions.
These may be applied before had, or through the `depression_corr`
argument in `process_flowdir()`.

Another factor to consider at this step is whether to burn a stream
vector into the DEM; ***ihydro*** implements a simplified stream burning
method that lowers the evation along the DEM by `burn_depth` meters. See
[here](https://proceedings.esri.com/library/userconf/proc99/proceed/papers/pap802/p802.htm#Trois)
for more detailed approaches.

``` r
# Outputs of all functions are always saved to output_filename by default,
# but can be included in function return with return_products=T (note this can
# be very slow for large regions)
output_filename_hydro <- file.path(ex_loc, "Processed_Hydrology.gpkg")

# Generates d8 flow direction and accumulation, extracts streams at a specified
# flow accumulation threshold
hydro_out <- process_flowdir(
  dem = toy_dem,
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  stream_keep_thresh = NULL,
  burn_slope_dist = 500,
  burn_slope_depth = 5,
  min_length = 10,
  depression_corr = "breach",
  threshold = 100L,
  return_products = T,
  output_filename = output_filename_hydro,
  temp_dir = NULL,
  verbose = T
)

# List files present in gpkg
ihydro_layers(hydro_out)
#>           layer_name data_type data_group
#> 1          Elevation    Raster      hydro
#> 2          dem_final    Raster      hydro
#> 3             dem_d8    Raster      hydro
#> 4       dem_accum_d8    Raster      hydro
#> 5   dem_accum_d8_sca    Raster      hydro
#> 6     dem_streams_d8    Raster      hydro
#> 7 dem_streams_d8_sub    Raster      hydro
#> 8         DEM_Extent    Vector       meta

# hydro_out$outfile # -> This is the full file path of the resulting geopackage (gpkg) file

# remaining outputs only present when `return_products` == T
# hydro_out$dem_final.tif # -> final dem after stream burning and depression correction
# hydro_out$dem_d8.tif # -> d8 flow direction
# hydro_out$dem_accum_d8.tif # -> d8 flow accumulation (cells)
# hydro_out$dem_accum_d8_sca.tif # -> d8 flow accumulation (specific catchment areas)
# hydro_out$dem_streams_d8.tif # -> extracted streams at specified `threshold`

# if `return_products` == F, all produces are only available in the gpkg file.
# terra and sf allow access to files directly in the gpkg file, whitebox
# requires them to be extracted to a folder

flow_accum <- read_ihydro(hydro_out, "dem_accum_d8")

plot(log10(flow_accum))
```

<img src="man/figures/README-unnamed-chunk-5-1.png" alt="" width="100%" />

To create an ihydro object from an existing geopackage (i.e., created
from a previous R run):

``` r
hydro_out_new <- as_ihydro(output_filename_hydro)
ihydro_layers(hydro_out_new)
#>           layer_name data_type data_group
#> 1          Elevation    Raster      hydro
#> 2          dem_final    Raster      hydro
#> 3             dem_d8    Raster      hydro
#> 4       dem_accum_d8    Raster      hydro
#> 5   dem_accum_d8_sca    Raster      hydro
#> 6     dem_streams_d8    Raster      hydro
#> 7 dem_streams_d8_sub    Raster      hydro
#> 8         DEM_Extent    Vector       meta
```

[Back to top](#1-introduction)

### 3.3 Generate vector geospatial analysis products with `generate_vectors()`

This function combines `generate_subbasins()` and `attrib_streamline()`
to produce subcatchment polygons, stream lines, stream links (downstream
most points along each subcatchment), stream points (stream line
represented as individual points).

Typically, observed responses are measured at discrete sampling
locations along the stream network. If the location information is to be
preserved (i.e., if samples are upstream and downstream of a particular
effluent outflow), the sampling points must be incorporated into the
network. This is done by splitting stream lines and subcatchments at
these points.

``` r
hydro_out <- generate_vectors(
  input = hydro_out,
  points = file.path(ex_loc, "sites.shp"), # These are optional sampling locations
  site_id_col = "site_id", # Column name in points layer that corresponds to
  #                      # unique IDs that will be available in data products
  snap_distance = 250L, # points that are more than 100m from closest stream are excluded
  break_on_noSnap = F, # default is to stop when any points don't snap, this will ignore that
  return_products = T,
  temp_dir = NULL,
  verbose = T
)

ihydro_layers(hydro_out)
#>            layer_name data_type    data_group
#> 1           Elevation    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8   stream_links_attr     Table         hydro
#> 9  stream_points_attr     Table         hydro
#> 10        site_id_col     Table          meta
#> 11     Subbasins_poly    Vector         hydro
#> 12       stream_lines    Vector         hydro
#> 13       stream_links    Vector         hydro
#> 14      stream_points    Vector         hydro
#> 15         DEM_Extent    Vector          meta
#> 16    original_points    Vector sample_points
#> 17     snapped_points    Vector sample_points

# Several important columns are used throughout the vector layers:
# `link_id` - identifies reaches/segments (stream length between two confluences)
# `trib_id` - identifies streams/tributaries, with the shortest channel getting
#           # a new trib_id at a confluence, and longest channel retaining the original ID
# `uslink_id` and `dslink_id`  - columns identify upstream and downstream links
# `ustrib_id` and `dstrib_id`  - columns identify upstream and downstream tributaries (longest
#  continuous flow-paths)

# If 'points' are provided, this function modifies the vector outputs by inserting
# links, and splitting lines/subbasins at `points`. Inserted points are given "link_id'
# values that increment with decimal places from downstream to upstream directions
# (i.e., 10.0 remains the pour point for the segment, and 10.1, 10.2,... identify
# sample points in an upstream direction).

# New layers added by `generate_vectors()`
# hydro_out$subbasins      # -> polygon subbasins attributed with `link_id` and reach
#                          #  contributing area (in m^2)
# hydro_out$stream_lines   # -> line vectors attributed with `link_id`
# hydro_out$points         # -> point vectors along lines identifying 'nodes' (confluence
#                          #  points), vs 'links' segments joining 'nodes', and also
#                          #  attributed with `link_id`, `trib_id`, upstream
#                          #  and downstream link and trib IDS and a number of extra attributes
# hydro_out$links          # -> point vector representing pour-points for subbasins,
#                          #  attributed with `link_id` and extra attributes
# hydro_out$snapped_points # -> provided points snapped to nearest segment. Any points
#                          #  beyond snap distance are removed, with a warning if
#                          #  break_on_noSnap == F.

tm_shape(hydro_out$subbasins) +
  tm_polygons(
    fill = "link_id",
    fill.scale = tm_scale(values = "viridis"),
    fill_alpha = 0.2,
    fill.legend = tm_legend_hide()
  ) +
  tm_shape(hydro_out$stream_lines) +
  tm_lines(
    col = "blue",
    col_alpha = 0.5,
    col.legend = tm_legend_hide(),
    lwd = 3
  ) +
  tm_shape(hydro_out$links) +
  tm_dots(
    fill = "yellow",
    fill.legend = tm_legend_hide(),
    size = 0.15,
    col = "black",
    col_alpha = 1
  )
```

<img src="man/figures/README-unnamed-chunk-7-1.png" alt="" width="100%" />

``` r
# Optional step, inserts sampling points into stream vectors, splitting subbasins
# and lines at sampling points, additional links inserted at sampling points as well

tm_shape(rast(hydro_out$dem_final.tif)) +
  tm_raster(
    col.scale = tm_scale(values = "cividis"),
    col.legend = tm_legend_hide()
  ) +
  tm_shape(hydro_out$stream_lines) +
  tm_lines(
    col = "red",
    col_alpha = 0.5,
    col.legend = tm_legend_hide(),
    lwd = 2
  ) +
  tm_shape(hydro_out$snapped_points %>% mutate(site_id = as.numeric(site_id))) +
  tm_dots(
    fill = "darkgray",
    fill.legend = tm_legend_hide(),
    size = 0.35,
    col = "black",
    col_alpha = 1,
    lwd = 1
  ) +
  tm_shape(read_sf(file.path(ex_loc, "sites.shp"))) +
  tm_dots(
    fill = "black",
    fill.legend = tm_legend_hide(),
    size = 0.35,
    col = "black",
    col_alpha = 1,
    lwd = 1
  )
```

<img src="man/figures/README-unnamed-chunk-8-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

### 3.4 Create lookup tables of flow-directions with `trace_flowpaths()`

To more efficiently generate catchments, look-ups are created that
identify all upstream and downstream links originating from each link.

``` r
hydro_out <- trace_flowpaths(
  input = hydro_out,
  pwise_dist = T, # This will calculate all downstream flow-connected pairwise distances
  pwise_all_links = F, # This will calculate all flow un-connected pairwise distances (can be very time consuming)
  temp_dir = NULL,
  return_products = T,
  verbose = T
)

ihydro_layers(hydro_out)
#>            layer_name data_type    data_group
#> 1           Elevation    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8        ds_flowpaths     Table     flow_path
#> 9        us_flowpaths     Table     flow_path
#> 10  stream_links_attr     Table         hydro
#> 11 stream_points_attr     Table         hydro
#> 12        site_id_col     Table          meta
#> 13   unnest_catchment     Table          meta
#> 14    fcon_pwise_dist     Table    pwise_dist
#> 15  funcon_pwise_dist     Table    pwise_dist
#> 16     Subbasins_poly    Vector         hydro
#> 17       stream_lines    Vector         hydro
#> 18       stream_links    Vector         hydro
#> 19      stream_points    Vector         hydro
#> 20         DEM_Extent    Vector          meta
#> 21    original_points    Vector sample_points
#> 22     snapped_points    Vector sample_points

head(hydro_out$us_flowpaths)
#> # A tibble: 6 × 2
#>   pour_point_id origin_link_id
#>   <chr>         <chr>         
#> 1 1             1             
#> 2 10            10            
#> 3 100           100           
#> 4 1000          125           
#> 5 1000          1096          
#> 6 1000          1095.1

head(hydro_out$ds_flowpaths %>% arrange(destination_link_id))
#> # A tibble: 6 × 2
#>   destination_link_id origin_link_id
#>   <chr>               <chr>         
#> 1 1                   1             
#> 2 10                  10            
#> 3 100                 100           
#> 4 1000                125           
#> 5 1000                1096          
#> 6 1000                1095.1

# Below we demonstrate how to extract the upstream and downstream flowpaths for specific points

# get all upstream link_ids from link_id 800
us_800 <- hydro_out$us_flowpaths %>%
  filter(pour_point_id == "800") 

# get all downstream link_ids from the link_id that corresponds with site_id = 62
ds_101.1 <- hydro_out$ds_flowpaths %>%
  filter(origin_link_id == hydro_out$snapped_points$link_id[hydro_out$snapped_points$site_id == "62"])

lines_out <- hydro_out$stream_lines %>%
  filter(
    link_id %in%
      us_800$origin_link_id |
      link_id %in% ds_101.1$destination_link_id
  )
sub_out <- hydro_out$subbasins %>%
  filter(
    link_id %in%
      us_800$origin_link_id |
      link_id %in% ds_101.1$destination_link_id
  )

tm_shape(sub_out) +
  tm_polygons(
    fill = "white",
    fill_alpha = 0.2,
    fill.legend = tm_legend_hide()
  ) +
  tm_shape(lines_out) +
  tm_lines(
    col = "blue",
    col_alpha = 0.5,
    col.legend = tm_legend_hide(),
    lwd = 3
  ) +
  tm_shape(hydro_out$links %>% filter(link_id %in% c("800", "101.1"))) +
  tm_dots(
    fill.legend = tm_legend_hide(),
    size = 0.45,
    col = "black",
    col_alpha = 1,
    lwd = 1
  ) +
  tm_layout(frame = FALSE)
```

<img src="man/figures/README-unnamed-chunk-9-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

### 3.5 Generate complete upstream catchment areas with `get_catchment()`

Once lookups are established, catchments can easily be retrieved

``` r
subbasin_catchments <- get_catchment(
  # retrieve catchment for an arbitrary reach
  input = hydro_out,
  sample_points = NULL,
  link_id = "838"
)

point_catchments <- get_catchment(
  # retrieve catchments at specified sampling points
  input = hydro_out,
  sample_points = c("1", "25"),
  link_id = NULL
)

tm_shape(bind_rows(subbasin_catchments, point_catchments)) +
  tm_polygons(
    col = "black",
    fill_alpha = 0.2,
    fill.legend = tm_legend_hide(),
    lwd = 4
  ) +
  tm_shape(hydro_out$stream_lines) +
  tm_lines(
    col = "blue",
    col_alpha = 0.5,
    col.legend = tm_legend_hide(),
    lwd = 2
  )
```

<img src="man/figures/README-unnamed-chunk-10-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

### 3.6 Generate entire hydrology workflow in one step.

The entire workflow above can be accomplished with a single function:

``` r
output_filename_hydro_sparse <- file.path(
  ex_loc,
  "Processed_Hydrology_sparse.gpkg"
)

# In this case we will use a higher stream initiation threshold to speed up calculation.

hydro_out_sparse <- process_hydrology(
  dem = toy_dem,
  output_filename = output_filename_hydro_sparse,
  # burn_streams=file.path(ex_loc,"streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  threshold = 500L,
  points = hydro_out$snapped_points,
  site_id_col = "site_id",
  break_on_noSnap = F,
  pwise_dist = T,
  pwise_all_links = F,
  return_products = F,
  temp_dir = NULL,
  verbose = F
)

ihydro_layers(hydro_out_sparse)
#>            layer_name data_type    data_group
#> 1           Elevation    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8        ds_flowpaths     Table     flow_path
#> 9        us_flowpaths     Table     flow_path
#> 10  stream_links_attr     Table         hydro
#> 11 stream_points_attr     Table         hydro
#> 12        site_id_col     Table          meta
#> 13   unnest_catchment     Table          meta
#> 14    fcon_pwise_dist     Table    pwise_dist
#> 15  funcon_pwise_dist     Table    pwise_dist
#> 16     Subbasins_poly    Vector         hydro
#> 17       stream_lines    Vector         hydro
#> 18       stream_links    Vector         hydro
#> 19      stream_points    Vector         hydro
#> 20         DEM_Extent    Vector          meta
#> 21    original_points    Vector sample_points
#> 22     snapped_points    Vector sample_points

# Since we didn't return the products, we'll verify the outputs exist in the gpkg file

tm_shape(read_sf(hydro_out_sparse$outfile, "Subbasins_poly")) +
  tm_polygons(col = "white", fill_alpha = 0.2, fill.legend = tm_legend_hide()) +
  tm_shape(read_sf(hydro_out_sparse$outfile, "stream_lines")) +
  tm_lines(
    col = "blue",
    col_alpha = 0.3,
    col.legend = tm_legend_hide(),
    lwd = 2
  ) +
  tm_shape(read_sf(hydro_out_sparse$outfile, "stream_links")) +
  tm_dots(
    col.legend = tm_legend_hide(),
    size = 0.2,
    col = "black",
    col_alpha = 1,
    lwd = 1
  )
```

<img src="man/figures/README-unnamed-chunk-11-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

## 4 Examining Pairwise Instream Distances

For more complete and thorough treatment on spatial autocorrelation in
stream systems, see [Zimmerman and Hoef
(2007)](https://www.fs.usda.gov/rm/boise/AWAE/projects/NationalStreamInternet/downloads/17ZimmermanVerHoef_TheTorgeg%20amForFluvialVariography.pdf).

In case we didn’t request pairwise distances in `trace_flowpaths()`, we
can calculate them separately with `generate_pdist()`. Below we
calculate a table that summaries relevant pairwise distance measures
between reaches.

Distances are point-to-point in-stream lengths. Each link is represented
by one point, set with `position`. By default (`"site_outlet"`), links
that end at a sampling point (those with a decimal `link_id`,
e.g. `10.1`) are measured from the sampling point, and all other links
from their midpoint, so distances between sampling points are exact, as
in SSN models. `position = "midpoint"` or `"outlet"` measure every link
from its midpoint or its outlet (pour point).

- Flow-connected pairs (`fcon_pwise_dist`): `directed_path_length` is
  the in-stream length from the origin’s point down to the destination’s
  point (the origin is upstream). `undirected_path_length` is the same
  value, and a link with itself is 0 apart.
- Flow-unconnected pairs (`funcon_pwise_dist`): `undirected_path_length`
  is `a + b`, where `a` and `b` are the in-stream lengths from each
  link’s point down to the confluence where their branches meet. The
  link below that confluence is not part of the distance.
  `directed_path_length` is 0.

For example, if link A flows through link X to a confluence with link B,
A and B are `len(A)/2 + len(X) + len(B)/2` apart with midpoints, and
`len(X)` apart with outlets, or by default when A and B end at sampling
points. Distances from ihydro 0.1.1 and earlier were whole-link sums
that also counted the link below the confluence twice for
flow-unconnected pairs, so they are not comparable.

``` r
# If pairwise distances were not requested with trace_flowpaths(), they can be added
# at any point after using generate_pdist()

hydro_out <- generate_pdist(
  input = hydro_out,
  return_products = T,
  pwise_all_links = T # This will calculate pairwise distances between all stream links
  #                 #  which can be very slow for dense stream networks
)

# New data available in `fcon_pwise_dist` and 'funcon_pwise_dist'
# *_pwise_dist # -> tables of downstream path lengths between each pair of link_ids,
#                   #    with flow-connected in-stream distances (directed_path_length),
#                   #    flow-unconnected in-stream distances (undirected_path_length),
#                   #    and proportions of shared catchments (prop_shared_catchment)
#                   #    and log-transformed catchment proportions (prop_shared_logcatchment)

ihydro_layers(hydro_out)
#>            layer_name data_type    data_group
#> 1           Elevation    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8        ds_flowpaths     Table     flow_path
#> 9        us_flowpaths     Table     flow_path
#> 10  stream_links_attr     Table         hydro
#> 11 stream_points_attr     Table         hydro
#> 12        site_id_col     Table          meta
#> 13   unnest_catchment     Table          meta
#> 14    fcon_pwise_dist     Table    pwise_dist
#> 15  funcon_pwise_dist     Table    pwise_dist
#> 16     Catchment_poly    Vector         hydro
#> 17     Subbasins_poly    Vector         hydro
#> 18       stream_lines    Vector         hydro
#> 19       stream_links    Vector         hydro
#> 20      stream_points    Vector         hydro
#> 21         DEM_Extent    Vector          meta
#> 22    original_points    Vector sample_points
#> 23     snapped_points    Vector sample_points

# funcon_pwise_dist is only available if pwise_all_links==T

hydro_out$pwise_dist <- bind_rows(
  read_ihydro(hydro_out, "fcon_pwise_dist") %>%
    mutate(dist_type = "Flow Connected"),
  read_ihydro(hydro_out, "funcon_pwise_dist") %>%
    mutate(dist_type = "Flow Unconnected")
)

head(hydro_out$pwise_dist)
#> # A tibble: 6 × 7
#>   origin destination directed_path_length prop_shared_catchment
#>   <chr>  <chr>                      <dbl>                 <dbl>
#> 1 1      1                             0                  1    
#> 2 10     10                            0                  1    
#> 3 10     1189                        495.                 0.129
#> 4 100    100                           0                  1    
#> 5 100    1119                        718.                 0.433
#> 6 100    1124                       1029.                 0.312
#> # ℹ 3 more variables: prop_shared_logcatchment <dbl>,
#> #   undirected_path_length <dbl>, dist_type <chr>

p1 <- hydro_out$stream_lines %>%
  mutate(link_id = as.character(link_id)) %>%
  left_join(
    hydro_out$pwise_dist %>%
      filter(dist_type == "Flow Connected") %>%
      filter(origin == "200"),
    by = c("link_id" = "destination")
  ) %>%
  tm_shape() +
  tm_lines(
    col = "directed_path_length",
    col.scale = tm_scale_continuous(values = "viridis"),
    col_alpha = 1,
    lwd = 2
  ) +
  tm_shape(hydro_out$links %>% filter(link_id == "200")) +
  tm_dots(
    fill.legend = tm_legend_hide(),
    size = 0.45,
    col = "black",
    col_alpha = 1,
    lwd = 1
  ) +
  tm_title("Flow connected path log-length from 200") +
  tm_layout(legend.outside = TRUE)

p2 <- hydro_out$stream_lines %>%
  mutate(link_id = as.character(link_id)) %>%
  left_join(
    hydro_out$pwise_dist %>%
      filter(origin == "200") %>%
      filter(dist_type == "Flow Unconnected"),
    by = c("link_id" = "destination"),
    multiple = "all"
  ) %>%
  tm_shape() +
  tm_lines(
    col = "undirected_path_length",
    col_alpha = 1,
    lwd = 2,
    col.scale = tm_scale_continuous(values = "viridis")
  ) +
  tm_shape(hydro_out$links %>% filter(link_id == "200")) +
  tm_dots(
    fill.legend = tm_legend_hide(),
    size = 0.45,
    col = "black",
    col_alpha = 1,
    lwd = 1
  ) +
  tm_title("Flow Unconnected path log-length from 99") +
  tm_layout(legend.outside = TRUE)

tmap_arrange(p1, p2, ncol = 1)
```

<img src="man/figures/README-unnamed-chunk-12-1.png" alt="" width="100%" />

Below. we take these distances and visualize them as heatmaps to
illustrate how pairwise distance matrices can be used to represent
spatial relationships among sites.

``` r
# Examine relationships among sampled sites.

# Get link_id for sampled points
sel_link_id <- hydro_out$snapped_points

# filter long table to selected sites, and convert to wide format

# This table describes the flow-connected in-stream distances at destination points (rows)
# from upstream origin points (columns)
dmat <- hydro_out$pwise_dist %>%
  filter(
    origin %in% sel_link_id$link_id & destination %in% sel_link_id$link_id
  ) %>%
  filter(origin != destination) %>%
  select(
    -prop_shared_catchment,
    -undirected_path_length,
    -prop_shared_logcatchment,
    -dist_type
  ) %>%
  rename(link_id = origin) %>%
  mutate(
    directed_path_length = ifelse(
      directed_path_length == 1 | is.na(directed_path_length),
      0,
      directed_path_length
    )
  ) %>%
  distinct() %>%
  filter(directed_path_length != 0) %>%
  pivot_wider(
    names_from = destination,
    values_from = directed_path_length,
    values_fill = 0
  ) %>%
  data.frame(check.names = F) %>%
  tibble::column_to_rownames("link_id") %>%
  log1p()

head(dmat)
#>          1030.1    994.1    962.1   1045.1   1007.1    965.1   1037.1    971.1
#> 1007.1 7.295994 8.330111 8.852841 9.395394 0.000000 0.000000 0.000000 0.000000
#> 1015.1 0.000000 0.000000 0.000000 8.485969 0.000000 0.000000 0.000000 0.000000
#> 1018.1 8.070965 8.678067 9.073379 9.529422 7.454030 0.000000 0.000000 0.000000
#> 1023.1 8.817608 9.151078 9.415071 9.759071 8.571438 7.994026 0.000000 0.000000
#> 1027.1 0.000000 0.000000 0.000000 8.459542 0.000000 0.000000 7.526772 7.909888
#> 1028.1 0.000000 7.839502 8.591612 9.251951 0.000000 0.000000 0.000000 0.000000
#>        1028.1 1049.1 1066.1 1063.1 1023.1 1018.1 1048.1 1069.1 1080.1 1086.1
#> 1007.1      0      0      0      0      0      0      0      0      0      0
#> 1015.1      0      0      0      0      0      0      0      0      0      0
#> 1018.1      0      0      0      0      0      0      0      0      0      0
#> 1023.1      0      0      0      0      0      0      0      0      0      0
#> 1027.1      0      0      0      0      0      0      0      0      0      0
#> 1028.1      0      0      0      0      0      0      0      0      0      0
#>        1084.1 900.1 793.1 710.1 856.1 901.1 929.1 881.1
#> 1007.1      0     0     0     0     0     0     0     0
#> 1015.1      0     0     0     0     0     0     0     0
#> 1018.1      0     0     0     0     0     0     0     0
#> 1023.1      0     0     0     0     0     0     0     0
#> 1027.1      0     0     0     0     0     0     0     0
#> 1028.1      0     0     0     0     0     0     0     0

# This table describes the proportions of shared catchments at destination points (rows)
# from upstream origin points (columns)
dmat2 <- hydro_out$pwise_dist %>%
  filter(
    origin %in% sel_link_id$link_id & destination %in% sel_link_id$link_id
  ) %>%
  filter(origin != destination) %>%
  select(
    -directed_path_length,
    -undirected_path_length,
    -prop_shared_catchment,
    -dist_type
  ) %>%
  rename(link_id = origin) %>%
  mutate(
    prop_shared_logcatchment = ifelse(
      prop_shared_logcatchment == 1 | is.na(prop_shared_logcatchment),
      1,
      prop_shared_logcatchment
    )
  ) %>%
  distinct() %>%
  filter(prop_shared_logcatchment != 0) %>%
  pivot_wider(
    names_from = destination,
    values_from = prop_shared_logcatchment,
    values_fill = 0
  ) %>%
  data.frame(check.names = F) %>%
  tibble::column_to_rownames("link_id")

head(dmat2)
#>           1030.1     994.1     962.1    1045.1    1007.1    965.1    1037.1
#> 1007.1 0.9872758 0.9755367 0.9667159 0.9409705 0.0000000 0.000000 0.0000000
#> 1015.1 0.0000000 0.0000000 0.0000000 0.7106289 0.0000000 0.000000 0.0000000
#> 1018.1 0.8724134 0.8620400 0.8542455 0.8314954 0.8836572 0.000000 0.0000000
#> 1023.1 0.9474450 0.9361795 0.9277146 0.9030079 0.9596559 0.976592 0.0000000
#> 1027.1 0.0000000 0.0000000 0.0000000 0.7334999 0.0000000 0.000000 0.8974317
#> 1028.1 0.0000000 0.8139152 0.8065558 0.7850757 0.0000000 0.000000 0.0000000
#>            971.1 1028.1 1049.1 1066.1 1063.1 1023.1 1018.1 1048.1 1069.1 1080.1
#> 1007.1 0.0000000      0      0      0      0      0      0      0      0      0
#> 1015.1 0.0000000      0      0      0      0      0      0      0      0      0
#> 1018.1 0.0000000      0      0      0      0      0      0      0      0      0
#> 1023.1 0.0000000      0      0      0      0      0      0      0      0      0
#> 1027.1 0.8881695      0      0      0      0      0      0      0      0      0
#> 1028.1 0.0000000      0      0      0      0      0      0      0      0      0
#>        1086.1 1084.1 900.1 793.1 710.1 856.1 901.1 929.1 881.1
#> 1007.1      0      0     0     0     0     0     0     0     0
#> 1015.1      0      0     0     0     0     0     0     0     0
#> 1018.1      0      0     0     0     0     0     0     0     0
#> 1023.1      0      0     0     0     0     0     0     0     0
#> 1027.1      0      0     0     0     0     0     0     0     0
#> 1028.1      0      0     0     0     0     0     0     0     0

# Here we multiply the matrices (using the proportions of shared catchments as a rough weighting scheme)
# calculate manhattan distances and generate a heatmap
(dmat * dmat2) %>%
  dist("man") %>%
  as.matrix() %>%
  heatmap()
```

<img src="man/figures/README-unnamed-chunk-13-1.png" alt="" width="100%" />

Using these relationships, we can perform a clustering analysis to
identify groups of sites with potentially high spatial autocorrelation.
These groups could for instance be used for cross-validation purposes.

``` r
# Using the above approach, we create 5 groups of spatially proximate points
km <- (dmat * dmat2) %>%
  dist("man") %>%
  hclust() %>%
  cutree(k = 5)

gps <- tibble::enframe(km, "link_id", "group") %>%
  mutate(link_id = as.numeric(link_id))

point_groups <- hydro_out$snapped_points %>%
  left_join(gps) %>%
  filter(!is.na(group))

# These can be used for cross-validation purposes to see how well the models extrapolate outside of
# sampled areas

tm_shape(hydro_out$subbasins) +
  tm_polygons(
    fill = "white",
    col_alpha = 0.5,
    fill.legend = tm_legend_hide()
  ) +
  tm_shape(hydro_out$stream_lines) +
  tm_lines(
    col = "blue",
    col_alpha = 1,
    col.legend = tm_legend_hide(),
    lwd = 1
  ) +
  tm_shape(point_groups) +
  tm_dots(
    col_alpha = 1,
    fill = "group",
    fill.scale = tm_scale_categorical(values = "hcl.dark2"),
    size = 0.75
  ) +
  tm_layout(legend.outside = TRUE)
```

<img src="man/figures/README-unnamed-chunk-14-1.png" alt="" width="100%" />

Finally, we’ll examine relationships among our response variable in
terms of in-stream distances, contrasting flow connected sites vs, flow
unconnected sites. Here we see greater differences between responses
with increasing in-stream distance. We expect greater similarity among
flow-connected than flow-unconnected sites, but don’t see it here. This
may be a product of this being an artificial data set.

``` r
# get response variables
response_table <- file.path(ex_loc, "sites.shp") %>%
  read_sf() %>%
  as_tibble() %>%
  select(site_id, value) %>%
  left_join(
    hydro_out$snapped_points %>% # join by snapped sites to get link_id values
      as_tibble() %>%
      select(site_id, link_id)
  ) %>%
  mutate(link_id = as.character(link_id))

# Combine pairwise data with values and examine spatial relationships.
dmat <- hydro_out$pwise_dist %>%
  filter(
    origin %in% sel_link_id$link_id & destination %in% sel_link_id$link_id
  ) %>%
  # Add response values for origin and destination points into the table
  left_join(
    response_table %>% rename(origin_value = value),
    by = c("origin" = "link_id")
  ) %>%
  left_join(
    response_table %>% rename(destination_value = value),
    by = c("destination" = "link_id")
  ) %>%
  mutate(value_diff = sqrt((origin_value - destination_value)^2)) %>% # Calculate the squared difference
  filter(origin != destination) %>%
  select(
    -dist_type,
    -site_id.x,
    -site_id.y,
    -origin_value,
    -destination_value
  ) %>%
  pivot_longer(
    c(
      directed_path_length,
      undirected_path_length,
      prop_shared_catchment,
      prop_shared_logcatchment
    ),
    names_to = "dist_type",
    values_to = "dist"
  ) %>%
  filter(!is.na(dist)) %>%
  mutate(
    `Distance Type` = case_when(
      dist_type == "directed_path_length" ~ "Flow Connected",
      dist_type == "undirected_path_length" ~ "Flow Unconnected",
      dist_type == "prop_shared_catchment" ~ "Shared Catchment",
      dist_type == "prop_shared_logcatchment" ~ "Shared log-Catchment",
    )
  ) %>%
  distinct()

dmat
#> # A tibble: 7,980 × 6
#>    origin destination value_diff dist_type                  dist `Distance Type`
#>    <chr>  <chr>            <dbl> <chr>                     <dbl> <chr>          
#>  1 1007.1 1030.1               1 directed_path_length    1.47e+3 Flow Connected 
#>  2 1007.1 1030.1               1 undirected_path_length  1.47e+3 Flow Unconnect…
#>  3 1007.1 1030.1               1 prop_shared_catchment   8.04e-1 Shared Catchme…
#>  4 1007.1 1030.1               1 prop_shared_logcatchme… 9.87e-1 Shared log-Cat…
#>  5 1007.1 994.1                1 directed_path_length    4.15e+3 Flow Connected 
#>  6 1007.1 994.1                1 undirected_path_length  4.15e+3 Flow Unconnect…
#>  7 1007.1 994.1                1 prop_shared_catchment   6.54e-1 Shared Catchme…
#>  8 1007.1 994.1                1 prop_shared_logcatchme… 9.76e-1 Shared log-Cat…
#>  9 1007.1 962.1                3 directed_path_length    6.99e+3 Flow Connected 
#> 10 1007.1 962.1                3 undirected_path_length  6.99e+3 Flow Unconnect…
#> # ℹ 7,970 more rows

require(ggplot2)
ggplot(
  dmat %>%
    filter(
      dist_type %in% c("directed_path_length", "undirected_path_length")
    ) %>%
    filter(dist > 0),
  aes(x = dist, y = value_diff, col = `Distance Type`)
) +
  geom_point(bins = 50) +
  geom_smooth(method = "gam", se = F) +
  theme_bw() +
  theme(legend.position = "bottom") +
  ylab("Pairwise Value Difference") +
  xlab("Pairwise Distance (m)") +
  scale_x_log10(labels = scales::comma) +
  facet_wrap(~`Distance Type`)
```

<img src="man/figures/README-unnamed-chunk-15-1.png" alt="" width="100%" />

Finally, we’ll do a similar comparison but using percent of shared
catchments. Here we expect pairwise differences to decrease as the
percent of shared catchments increases.

``` r
ggplot(
  dmat %>%
    filter(
      dist_type %in% c("prop_shared_catchment", "prop_shared_logcatchment")
    ) %>%
    filter(dist > 0),
  aes(x = dist, y = value_diff, colour = `Distance Type`)
) +
  geom_point() +
  geom_smooth(method = "gam", se = F) +
  theme_bw() +
  theme(legend.position = "bottom") +
  ylab("Pairwise Value Difference") +
  xlab("Percent of shared catchments (Flow Connected only)") +
  scale_x_continuous(labels = scales::percent) +
  facet_wrap(~`Distance Type`, scales = "free_x")
```

<img src="man/figures/README-unnamed-chunk-16-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

## 5 Process layers of interest

### 5.1 Separate from hydrology products

Layers of interest (loi) represent the features on the landscape we are
interested in relating to the observed responses in the stream. These
can include: land-cover, climate, geology, soils, NDVI, slope, etc.

``` r
## Predictors from openSTARS
ex_data("landuse_r.tif") %>%
  setNames("LC") %>%
  writeRaster(file.path(ex_loc, "LC.tif"), overwrite = T)

writeVector(
  ex_data("geology.shp"),
  file.path(ex_loc, "geology.shp"),
  overwrite = T
)
writeVector(
  ex_data("pointsources.shp"),
  file.path(ex_loc, "pointsources.shp"),
  overwrite = T
)

landuse_r_path <- file.path(ex_loc, "LC.tif")
geology_path <- file.path(ex_loc, "geology.shp")
pointsources_path <- file.path(ex_loc, "pointsources.shp")

read_sf(pointsources_path) %>%
  mutate(pointsource = "pontsrc") %>%
  st_buffer(60) %>%
  write_sf(file.path(ex_loc, "pointsources.shp"), overwrite = T)

pointsources_path <- file.path(ex_loc, "pointsources.shp")


# Numeric Raster

wbt_slope(
  dem = file.path(ex_loc, "toy_dem.tif"),
  output = file.path(ex_loc, "slope.tif")
)

# Combine loi layers
output_filename_loi <- file.path(ex_loc, "Processed_loi.gpkg")

# This function standardizes numeric and categorical loi layers.

loi_combined <- process_loi(
  dem = toy_dem,
  num_inputs = list(
    # Can be given as a mixture of input types (file paths, or any sf or terra format)
    slope = file.path(ex_loc, "slope.tif")
  ),
  cat_inputs = list(
    # Can be given as a mixture of input types (file paths, or any sf or terra format)
    landcover = landuse_r_path,
    geology = geology_path,
    pointsources = pointsources_path
  ),
  variable_names = list(
    # any unlisted inputs will be used in their entirety
    geology = "GEO_NAME", # names listed here will subset those attributes or layers from the inputs
    pointsources = "pontsrc"
  ),
  output_filename = output_filename_loi,
  return_products = T,
  temp_dir = NULL,
  verbose = T
)

ihydro_layers(loi_combined)
#>         layer_name data_type data_group
#> 1    GEO_NAME_CZam    Raster        loi
#> 2    GEO_NAME_CZbg    Raster        loi
#> 3    GEO_NAME_CZfg    Raster        loi
#> 4     GEO_NAME_CZg    Raster        loi
#> 5    GEO_NAME_CZig    Raster        loi
#> 6    GEO_NAME_CZlg    Raster        loi
#> 7    GEO_NAME_CZve    Raster        loi
#> 8      GEO_NAME_Km    Raster        loi
#> 9             LC_1    Raster        loi
#> 10            LC_2    Raster        loi
#> 11            LC_3    Raster        loi
#> 12            LC_4    Raster        loi
#> 13            LC_5    Raster        loi
#> 14            LC_6    Raster        loi
#> 15            LC_7    Raster        loi
#> 16 pontsrc_pontsrc    Raster        loi
#> 17           slope    Raster        loi
#> 18        loi_meta     Table       meta
#> 19      DEM_Extent    Vector       meta
```

All categorical layers have been transformed to rasters with 1
indicating presence, and NA for absence. The layers have been rescaled
and projected to match the DEM

``` r
plot(loi_combined$cat_inputs, type = "classes", col = "darkgreen")
```

<img src="man/figures/README-unnamed-chunk-18-1.png" alt="" width="100%" />

All numeric layers have been rescaled and projected to match the DEM.

``` r
plot(loi_combined$num_inputs, type = "continuous")
```

<img src="man/figures/README-unnamed-chunk-19-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

### 5.2 Together with hydrology products

Instead of processing the loi separately (as was done above), they can
instead be added to the completed workflow, and added to the existing
gpkg file for convenient file storage/organization.

``` r
# In this case, we will use our previously calculated loi results, but if `process_loi`
# is run with an input parameter specified, the loi rasters will be added to the
# output. This can make for convenient data storage.

hydro_out_sparse <- process_loi(
  input = hydro_out_sparse,
  num_inputs = list(
    # Can be given as a mixture of input types (file paths, or any sf or terra format)
    slope = file.path(ex_loc, "slope.tif")
  ),
  cat_inputs = list(
    # Can be given as a mixture of input types (file paths, or any sf or terra format)
    landcover = landuse_r_path,
    geology = geology_path,
    pointsources = pointsources_path
  ),
  variable_names = list(
    # any unlisted inputs will be used in their entirety
    geology = "GEO_NAME", # names listed here will subset those attributes or layers from the inputs
    pointsources = "pontsrc"
  ),
  return_products = F, # these layers can get large, and it is generally not advised to return them into R
  temp_dir = NULL,
  verbose = F
)

ihydro_layers(hydro_out_sparse)
#>            layer_name data_type    data_group
#> 1           Elevation    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8       GEO_NAME_CZam    Raster           loi
#> 9       GEO_NAME_CZbg    Raster           loi
#> 10      GEO_NAME_CZfg    Raster           loi
#> 11       GEO_NAME_CZg    Raster           loi
#> 12      GEO_NAME_CZig    Raster           loi
#> 13      GEO_NAME_CZlg    Raster           loi
#> 14      GEO_NAME_CZve    Raster           loi
#> 15        GEO_NAME_Km    Raster           loi
#> 16               LC_1    Raster           loi
#> 17               LC_2    Raster           loi
#> 18               LC_3    Raster           loi
#> 19               LC_4    Raster           loi
#> 20               LC_5    Raster           loi
#> 21               LC_6    Raster           loi
#> 22               LC_7    Raster           loi
#> 23    pontsrc_pontsrc    Raster           loi
#> 24              slope    Raster           loi
#> 25       ds_flowpaths     Table     flow_path
#> 26       us_flowpaths     Table     flow_path
#> 27  stream_links_attr     Table         hydro
#> 28 stream_points_attr     Table         hydro
#> 29           loi_meta     Table          meta
#> 30        site_id_col     Table          meta
#> 31   unnest_catchment     Table          meta
#> 32    fcon_pwise_dist     Table    pwise_dist
#> 33  funcon_pwise_dist     Table    pwise_dist
#> 34     Subbasins_poly    Vector         hydro
#> 35       stream_lines    Vector         hydro
#> 36       stream_links    Vector         hydro
#> 37      stream_points    Vector         hydro
#> 38         DEM_Extent    Vector          meta
#> 39    original_points    Vector sample_points
#> 40     snapped_points    Vector sample_points
```

[Back to top](#1-introduction)

## 6 Calculate (weighted) spatial summaries:

New research is showing that the presence of particular features on the
landscape is not always sufficient to predict the in-stream response to
those features, and the location of those features relative to the
locations of streams and areas of higher flow accumulation is very
important (Peterson ***et al.*** 2011).

***ihydro*** provides functions for calculating weighted spatial
summaries: `prep_weights()` and `fasttrib_points()`. The weighting
schemes follow ***hydroweight*** (Kielstra ***et al.*** 2021), with
distances measured along the flow path and `inv()` the `inv_function`:

- **lumped**: every cell of the catchment counts equally.
- **iFLS**: `inv(flow distance to the nearest stream)`.
- **HAiFLS**: `iFLS * (flow accumulation + 1)`, excluding stream cells.
- **iFLO**: `inv(flow distance to the sampling point or reach outlet)`.
- **HAiFLO**: `iFLO * (flow accumulation + 1)`, excluding the outlet
  cell.

Distance-weighted means are `sum(w x) / sum(w)`, and distance-weighted
SDs follow `hydroweight::hydroweight_attributes()` (see
`?fasttrib_points`).

### 6.1 At specific sampling points

``` r
final_attributes_sub <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(tempdir(), "sample_points_wgtattr.csv"),
  loi_file = output_filename_loi, # specify loi file, if NULL, function will look for loi in 'input'
  loi_cols = NULL, # Specify loi columns to use, if NULL, all will be used
  iDW_file = NULL, # NULL: weights are computed for these targets in a temporary file (see prep_weights())
  sample_points = c("1", "25", "80"),
  link_id = NULL,
  weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  loi_numeric_stats = c("mean", "sd", "median", "min", "max", "sum"),
  quantiles = c(0.25, 0.5, 0.75), # lumped medians/quantiles use the catchment polygons
  inv_function = function(x) { # used when iDW_file = NULL
    (x * 0.001 + 1)^-1
  },
  # temp_dir=NULL,
  verbose = T
)

final_attributes_sub
#> # A tibble: 3 × 103
#>   link_id site_id slope_lumped_median slope_lumped_q25 slope_lumped_q50
#>   <chr>   <chr>                 <dbl>            <dbl>            <dbl>
#> 1 1095.1  1                      2.88             2.03             2.88
#> 2 1045.1  25                     3.15             1.90             3.15
#> 3 546.1   80                     2.24             1.62             2.24
#> # ℹ 98 more variables: slope_lumped_q75 <dbl>, slope_lumped_mean <dbl>,
#> #   slope_lumped_sd <dbl>, slope_lumped_min <dbl>, slope_lumped_max <dbl>,
#> #   slope_lumped_sum <dbl>, LC_1_lumped_prop <dbl>, LC_2_lumped_prop <dbl>,
#> #   LC_3_lumped_prop <dbl>, LC_4_lumped_prop <dbl>, LC_5_lumped_prop <dbl>,
#> #   LC_6_lumped_prop <dbl>, LC_7_lumped_prop <dbl>,
#> #   GEO_NAME_CZfg_lumped_prop <dbl>, GEO_NAME_CZbg_lumped_prop <dbl>,
#> #   GEO_NAME_CZam_lumped_prop <dbl>, GEO_NAME_Km_lumped_prop <dbl>, …
```

[Back to top](#1-introduction)

### 6.2 At all sampled points

``` r
final_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(tempdir(), "sample_points_wgtattr.csv"),
  loi_file = output_filename_loi,
  loi_cols = NULL,
  iDW_file = NULL,
  sample_points = hydro_out$snapped_points$site_id, # here we specify all sampling points
  link_id = NULL,
  weighting_scheme = c("lumped", "iFLS", "iFLO", "HAiFLO", "HAiFLS"),
  loi_numeric_stats = c("mean", "sd", "min", "max"),
  inv_function = function(x) {
    (x * 0.001 + 1)^-1
  },
  temp_dir = NULL,
  verbose = F
)


final_attributes
#> # A tibble: 60 × 94
#>    link_id site_id slope_lumped_mean slope_lumped_sd slope_lumped_min
#>    <chr>   <chr>               <dbl>           <dbl>            <dbl>
#>  1 1110.1  41                   2.41            1.56          0.00253
#>  2 1095.1  1                    3.02            1.45          0.213  
#>  3 98.1    62                   3.04            1.81          0.0667 
#>  4 138.1   26                   2.82            1.36          0.152  
#>  5 1079.1  32                   2.63            1.50          0.0404 
#>  6 1080.1  4                    3.37            1.74          0.105  
#>  7 1086.1  43                   2.95            1.66          0.00253
#>  8 170.1   63                   4.96            2.26          0.778  
#>  9 1049.1  7                    2.77            1.76          0.0323 
#> 10 1042.1  5                    2.55            1.60          0.0323 
#> # ℹ 50 more rows
#> # ℹ 89 more variables: slope_lumped_max <dbl>, LC_1_lumped_prop <dbl>,
#> #   LC_2_lumped_prop <dbl>, LC_3_lumped_prop <dbl>, LC_4_lumped_prop <dbl>,
#> #   LC_5_lumped_prop <dbl>, LC_6_lumped_prop <dbl>, LC_7_lumped_prop <dbl>,
#> #   GEO_NAME_CZfg_lumped_prop <dbl>, GEO_NAME_CZbg_lumped_prop <dbl>,
#> #   GEO_NAME_CZam_lumped_prop <dbl>, GEO_NAME_Km_lumped_prop <dbl>,
#> #   GEO_NAME_CZg_lumped_prop <dbl>, GEO_NAME_CZve_lumped_prop <dbl>, …
```

[Back to top](#1-introduction)

### 6.3 Across entire study area `fasttrib_points()`

In order to make predictions across the landscape, we will need to
calculate our attributes across the landscape as well. We leave
`sample_points` and `link_id` as NULL to predict across all reaches. For
iFLO and HAiFLO, each reach is then weighted by the flow distance to its
own outlet (the downstream end of the reach).

Here the weighting layers are first saved with `prep_weights()`, so they
can be reused by later `fasttrib_points()` calls (e.g., with other
layers of interest). Outlet-targeted layers (iFLO, HAiFLO) are stored
per group of non-overlapping catchments (`iFLO_unn_group<id>`).

``` r
# This step is optional: it saves the inverse-distance weighting rasters in a separate
# GeoPackage. They can be large, so consider whether they are needed before storing.
# Without it (iDW_file = NULL), fasttrib_points() computes the weights it needs on the fly.

dw_time <- system.time(
  Processed_HW <- prep_weights(
    input = hydro_out,
    output_filename = file.path(tempdir(), "Processed_HW_out.gpkg"),
    weighting_scheme = c("iFLS", "iFLO", "HAiFLO", "HAiFLS"),
    verbose = T
  )
)

fasttrib_points_time <- system.time(
  final_attributes_all <- fasttrib_points(
    input = hydro_out,
    out_filename = file.path(tempdir(), "all_reaches_wgtattr.csv"),
    loi_file = output_filename_loi,
    loi_cols = NULL,
    iDW_file = Processed_HW, # use previously calculated weights
    sample_points = NULL, # by specifying neither sample_points nor link_id
    link_id = NULL, #   we get all reaches
    weighting_scheme = c("lumped", "iFLS", "iFLO", "HAiFLO", "HAiFLS"),
    loi_numeric_stats = c("mean", "sd", "min", "max"),
    temp_dir = NULL,
    verbose = T
  )
)

paste0("prep_weights() took ",
       round(dw_time[3] / 60, 2),
       " minutes with ",
       future::nbrOfWorkers(),
       " cores.")
#> [1] "prep_weights() took 6.11 minutes with 4 cores."

paste0("fasttrib_points() took ",
       round(fasttrib_points_time[3] / 60, 2),
       " minutes to calculate ",
       ncol(final_attributes_all) - 1,
       " attributes across ",
       nrow(final_attributes_all),
       " reaches with ",
       future::nbrOfWorkers(),
       " cores.")
#> [1] "fasttrib_points() took 0.44 minutes to calculate 93 attributes across 1247 reaches with 4 cores."
```

[Back to top](#1-introduction)

## 7 Example Modelling

### 7.1 Train a Random Forest Model

We’ll finish off with a brief demonstration of how to use the geospatial
products calculated above to build, and validate a predictive model.
First we’ll create a combined dataset:

``` r
# As we will ultimately be predicting to our sparse landscape, we will only keep
# autocorrelation variables that are relevant to the sparse landscape. This would
# not necessarily be required if predicting to the more dense landscape.

# get response variables
response_table <- file.path(ex_loc, "sites.shp") %>%
  read_sf() %>%
  as_tibble() %>%
  select(site_id, value) %>%
  left_join(
    hydro_out$links %>%
      as_tibble() %>%
      select(site_id, link_id) %>%
      mutate(site_id = as.character(site_id))
  ) %>%
  mutate(link_id = as.character(link_id)) %>%
  filter(!is.na(link_id))

head(response_table)
#> # A tibble: 6 × 3
#>   site_id value link_id
#>   <chr>   <dbl> <chr>  
#> 1 1           1 1095.1 
#> 2 4           1 1080.1 
#> 3 5           1 1042.1 
#> 4 7           1 1049.1 
#> 5 8           1 1066.1 
#> 6 11          2 1063.1

# Columns for spatial cross-validation
# Here we will use a matrix of directed path lengths to perform the
# spatial cross-validation:
clust_data <- hydro_out$pwise_dist %>%
  filter(origin %in% response_table$link_id) %>%
  filter(origin != destination) %>%
  select(
    -prop_shared_catchment,
    -undirected_path_length,
    -prop_shared_logcatchment,
    -dist_type
  ) %>%
  rename(link_id = origin) %>%
  mutate(
    directed_path_length = ifelse(
      directed_path_length == 1 | is.na(directed_path_length),
      0,
      directed_path_length
    )
  ) %>%
  distinct() %>%
  filter(directed_path_length != 0) %>%
  pivot_wider(
    names_from = destination,
    values_from = directed_path_length,
    values_fill = 0
  ) %>%
  data.frame(check.names = F) %>%
  tibble::column_to_rownames("link_id") %>%
  log1p() %>%
  tibble::rownames_to_column("link_id") %>%
  as_tibble() %>%
  rename_with(.cols = c(everything(), -link_id), .fn = ~ paste0("CLUST_", .))

head(clust_data)
#> # A tibble: 6 × 234
#>   link_id CLUST_1007 CLUST_1117 CLUST_1030.1 CLUST_1030 CLUST_985 CLUST_1070
#>   <chr>        <dbl>      <dbl>        <dbl>      <dbl>     <dbl>      <dbl>
#> 1 1007.1        5.60       6.48         7.30       7.51      7.78       7.96
#> 2 1015.1        0          0            0          0         0          0   
#> 3 1018.1        7.60       7.77         8.07       8.18      8.33       8.43
#> 4 1023.1        8.62       8.69         8.82       8.87      8.95       9.00
#> 5 1027.1        0          0            0          0         0          0   
#> 6 1028.1        0          0            0          0         0          7.12
#> # ℹ 227 more variables: CLUST_1006 <dbl>, CLUST_961 <dbl>, CLUST_1032 <dbl>,
#> #   CLUST_972 <dbl>, CLUST_994.1 <dbl>, CLUST_994 <dbl>, CLUST_1011 <dbl>,
#> #   CLUST_960 <dbl>, CLUST_937 <dbl>, CLUST_1022 <dbl>, CLUST_984 <dbl>,
#> #   CLUST_964 <dbl>, CLUST_930 <dbl>, CLUST_962.1 <dbl>, CLUST_962 <dbl>,
#> #   CLUST_936 <dbl>, CLUST_969 <dbl>, CLUST_1135 <dbl>, CLUST_949 <dbl>,
#> #   CLUST_968 <dbl>, CLUST_992 <dbl>, CLUST_974 <dbl>, CLUST_905 <dbl>,
#> #   CLUST_1055 <dbl>, CLUST_952 <dbl>, CLUST_959 <dbl>, CLUST_990 <dbl>, …

# Combine the data into a single dataset.
comb_data <- response_table %>%
  left_join(
    final_attributes %>% mutate(site_id = as.character(site_id)) # replaces missing proportions with 0's
  ) %>%
  left_join(
    hydro_out$pwise_dist %>%
      filter(origin %in% response_table$link_id) %>%
      select(origin, destination, prop_shared_catchment) %>%
      filter(origin != destination) %>%
      rename(link_id = destination) %>%
      mutate(origin = paste0("Prop_catch_", origin)) %>%
      mutate(
        prop_shared_catchment = ifelse(
          prop_shared_catchment == 1 | is.na(prop_shared_catchment),
          0,
          prop_shared_catchment
        )
      ) %>%
      distinct() %>%
      filter(prop_shared_catchment != 0) %>%
      pivot_wider(
        names_from = origin,
        values_from = prop_shared_catchment,
        values_fill = 0
      )
  ) %>%
  left_join(clust_data) %>%
  filter(!is.na(link_id)) %>%
  mutate(across(starts_with("Prop_catch_"), ~ ifelse(is.na(.), 0, .)))

head(comb_data)
#> # A tibble: 6 × 388
#>   site_id value link_id slope_lumped_mean slope_lumped_sd slope_lumped_min
#>   <chr>   <dbl> <chr>               <dbl>           <dbl>            <dbl>
#> 1 1           1 1095.1               3.02            1.45           0.213 
#> 2 4           1 1080.1               3.37            1.74           0.105 
#> 3 5           1 1042.1               2.55            1.60           0.0323
#> 4 7           1 1049.1               2.77            1.76           0.0323
#> 5 8           1 1066.1               3.24            1.89           0.0323
#> 6 11          2 1063.1               3.41            2.22           0.0323
#> # ℹ 382 more variables: slope_lumped_max <dbl>, LC_1_lumped_prop <dbl>,
#> #   LC_2_lumped_prop <dbl>, LC_3_lumped_prop <dbl>, LC_4_lumped_prop <dbl>,
#> #   LC_5_lumped_prop <dbl>, LC_6_lumped_prop <dbl>, LC_7_lumped_prop <dbl>,
#> #   GEO_NAME_CZfg_lumped_prop <dbl>, GEO_NAME_CZbg_lumped_prop <dbl>,
#> #   GEO_NAME_CZam_lumped_prop <dbl>, GEO_NAME_Km_lumped_prop <dbl>,
#> #   GEO_NAME_CZg_lumped_prop <dbl>, GEO_NAME_CZve_lumped_prop <dbl>,
#> #   GEO_NAME_CZig_lumped_prop <dbl>, GEO_NAME_CZlg_lumped_prop <dbl>, …
```

Then, we’ll follow the tidymodels workflow from here:
<https://www.tidymodels.org/>.

``` r
# install.packages("tidymodels")
require(tidymodels)
# install.packages("recipes")
require(recipes)
# install.packages("ranger")
require(ranger)

# Define Model - tune 3 main parameters
rf_mod <- rand_forest(
  trees = tune(),
  mtry = tune(),
  min_n = tune()
) %>%
  set_engine(
    "ranger",
    keep.inbag = TRUE,
    quantreg = TRUE,
    splitrule = "extratrees",
    num.random.splits = 25,
  ) %>%
  set_mode("regression")

# Setup recipes, define column roles, and preprocessing steps
recip <- recipe(
  x = comb_data %>%
    select(
      -starts_with("CLUST_"),
      -contains("site_id"),
      -contains("link_id"),
      -contains("pour_point_id"),
      -contains("status")
    )
) %>%
  update_role(c(everything()), new_role = "predictor") %>%
  update_role(value, new_role = "outcome") %>%
  step_zv(starts_with("Prop_catch_")) %>% # remove variables with zero variance
  step_nzv(
    contains("lumped"),
    contains("iFLS"),
    contains("iFLO")
  ) # remove variables with near zero variance

# Setup Cross-Validation Strategies
set.seed(1234)
cv_strats <- list(
  standard = vfold_cv(comb_data, v = 5), # standard random leave group_out cross-validation
  spatial = clustering_cv(
    comb_data, # using spatial information to leave out groups of nearby stations
    cluster_function = "hclust", # hclust did a decent job clustering sites previously
    vars = colnames(comb_data)[grepl("CLUST_", colnames(comb_data))],
    v = 5
  )
)

# Map hold-out data for each cross-validation fold
spatial_cv <- map2(
  cv_strats$spatial$splits,
  1:length(cv_strats$spatial$splits),
  function(x, y) {
    tm_shape(hydro_out$stream_lines) +
      tm_lines(
        col = "blue",
        col_alpha = 0.3,
        col.legend = tm_legend_hide(),
        lwd = 2
      ) +
      tm_shape(hydro_out$links[
        hydro_out$links$link_id %in% assessment(x)$link_id,
      ]) +
      tm_dots(
        col.legend = tm_legend_hide(),
        size = 0.3,
        col = "black",
        col_alpha = 1,
        lwd = 1
      ) +
      tm_title(paste0("Spatial CV", y)) +
      tm_layout()
  }
)

standard_cv <- map2(
  cv_strats$standard$splits,
  1:length(cv_strats$standard$splits),
  function(x, y) {
    tm_shape(hydro_out$stream_lines) +
      tm_lines(
        col = "blue",
        col_alpha = 0.3,
        col.legend = tm_legend_hide(),
        lwd = 2
      ) +
      tm_shape(hydro_out$links[
        hydro_out$links$link_id %in% assessment(x)$link_id,
      ]) +
      tm_dots(
        col.legend = tm_legend_hide(),
        size = 0.3,
        col = "black",
        col_alpha = 1,
        lwd = 1
      ) +
      tm_title(paste0("Standard CV", y)) +
      tm_layout()
  }
)

tmap_arrange(c(spatial_cv, standard_cv), ncol = 5)
```

<img src="man/figures/README-unnamed-chunk-25-1.png" alt="" width="100%" />

We see the spatial cross-validation hold-out sites cluster nicely
together, whereas the standard cross-validation are randomly distributed
across the region. Depending on the purpose of the model, we may favour
one type of cross-validation over another.

``` r
# Setup final workflow
wf <- workflow() %>%
  add_model(rf_mod) %>%
  add_recipe(recip)

# Run cross-validation strategies

# tune_grid() can only work in parallel with the doParallel package
plan(sequential)
#
library(doParallel)
cl <- makeCluster(4)
registerDoParallel(cl)
set.seed(1234)

par_info <- hardhat::extract_parameter_set_dials(rf_mod) %>%
  finalize(bake(prep(recip, comb_data), comb_data)) %>%
  update(trees = dials::trees(range = c(100L, 1000L))) # Must increase the default number of trees to get quantile predictions

final_out <- map(
  cv_strats,
  ~ tune_grid(
    wf,
    resamples = .,
    metrics = metric_set(mae, rmse, rsq),
    param_info = par_info,
    grid = 200 # Choose 200 random hyper-parameter configurations
  )
)

stopCluster(cl)

# We expect the standard cross-validation to have higher accuracy than spatial
# cross-validation because the spatial autocorrelation variables should allow more accurate
# predictions from nearby sites. Conversely, the spatial cross-validation models
# show the best possible accuracy for predicting beyond the spatial extents of
# Where the data was collected.

map_dfr(
  final_out,
  show_best,
  n = 5,
  metric = "mae",
  .id = "Cross-validation strategy"
)
#> # A tibble: 10 × 10
#>    `Cross-validation strategy`  mtry trees min_n .metric .estimator  mean     n
#>    <chr>                       <int> <int> <int> <chr>   <chr>      <dbl> <int>
#>  1 standard                       59   574     3 mae     standard    2.17     5
#>  2 standard                      111   552     5 mae     standard    2.17     5
#>  3 standard                       56   746     3 mae     standard    2.18     5
#>  4 standard                       53   122     7 mae     standard    2.19     5
#>  5 standard                       77   615     7 mae     standard    2.20     5
#>  6 spatial                        40   118    15 mae     standard    2.43     5
#>  7 spatial                        85   547    13 mae     standard    2.44     5
#>  8 spatial                       124   104     2 mae     standard    2.44     5
#>  9 spatial                        70   163    11 mae     standard    2.44     5
#> 10 spatial                        70   959     5 mae     standard    2.45     5
#> # ℹ 2 more variables: std_err <dbl>, .config <chr>

map_dfr(
  final_out,
  show_best,
  n = 5,
  metric = "rsq",
  .id = "Cross-validation strategy"
)
#> # A tibble: 10 × 10
#>    `Cross-validation strategy`  mtry trees min_n .metric .estimator  mean     n
#>    <chr>                       <int> <int> <int> <chr>   <chr>      <dbl> <int>
#>  1 standard                      111   552     5 rsq     standard   0.350     5
#>  2 standard                       99   204    15 rsq     standard   0.348     5
#>  3 standard                      118   380     6 rsq     standard   0.348     5
#>  4 standard                      119   484    12 rsq     standard   0.340     5
#>  5 standard                      105   828    10 rsq     standard   0.339     5
#>  6 spatial                        53   122     7 rsq     standard   0.228     5
#>  7 spatial                        31   149    36 rsq     standard   0.226     5
#>  8 spatial                         1   100     2 rsq     standard   0.218     5
#>  9 spatial                         2   416    18 rsq     standard   0.214     5
#> 10 spatial                        41   326    27 rsq     standard   0.213     5
#> # ℹ 2 more variables: std_err <dbl>, .config <chr>
```

Next we build the final model. We will use the hyper-parameters that
yielded the highest mean absolute error (mae) prediction accuracy using
standard cross-validation. The spatial cross-validation may provide
better predictions as the distance from sampled areas increases, but
with so few samples, it is difficult to evaluate that aspect of the
model.

``` r
# We will use mae to select best metrics overall as it is better suited
# for model selection in this context than r^2

best_tunes <- map(final_out, select_best, metric = "mae")

best_tunes
#> $standard
#> # A tibble: 1 × 4
#>    mtry trees min_n .config          
#>   <int> <int> <int> <chr>            
#> 1    59   574     3 pre0_mod118_post0
#> 
#> $spatial
#> # A tibble: 1 × 4
#>    mtry trees min_n .config          
#>   <int> <int> <int> <chr>            
#> 1    40   118    15 pre0_mod079_post0

# Final ranger results
final_model <- finalize_workflow(wf, best_tunes$standard) %>%
  fit(comb_data) %>%
  extract_fit_engine()

# Overall observed vs expected leaves room for improvement, but is acceptable
# given the small data size and limited predictor consideration

tibble(
  Observed = comb_data$value,
  Predicted = predict(
    final_model,
    data = bake(prep(recip), new_data = comb_data)
  )$predictions
) %>%
  ggplot(aes(x = Observed, y = Predicted)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(limits = c(0, 10)) +
  scale_y_continuous(limits = c(0, 10)) +
  theme_bw()
```

<img src="man/figures/README-unnamed-chunk-27-1.png" alt="" width="100%" />

Finally, we will use the model to predict across the whole landscape.
First we’ll assemble a table to predict from:

``` r
prediction_data <- final_attributes_all %>%
  left_join(
    # Add spatial autocorrelation variables
    hydro_out$pwise_dist %>%
      filter(origin %in% response_table$link_id) %>%
      select(origin, destination, prop_shared_catchment) %>%
      filter(origin != destination) %>%
      rename(link_id = destination) %>%
      mutate(origin = paste0("Prop_catch_", origin)) %>%
      mutate(
        prop_shared_catchment = ifelse(
          prop_shared_catchment == 1 | is.na(prop_shared_catchment),
          0,
          prop_shared_catchment
        )
      ) %>%
      distinct() %>%
      filter(prop_shared_catchment != 0) %>%
      pivot_wider(
        names_from = origin,
        values_from = prop_shared_catchment,
        values_fill = 0
      ),
    by = c("link_id")
  ) %>%
  mutate(across(starts_with("Prop_catch_"), ~ ifelse(is.na(.), 0, .))) %>%
  tidyr::drop_na(c(everything(), -site_id))

prediction_data
#> # A tibble: 1,247 × 154
#>    link_id site_id slope_lumped_mean slope_lumped_sd slope_lumped_min
#>    <chr>   <chr>               <dbl>           <dbl>            <dbl>
#>  1 5       <NA>                 3.97            1.88           0.178 
#>  2 4       <NA>                 4.81            2.39           0.385 
#>  3 1191    <NA>                 3.94            1.92           0.0656
#>  4 1193    <NA>                 4.06            2.29           0.119 
#>  5 1194    <NA>                 3.64            2.24           0.0577
#>  6 1196    <NA>                 3.62            2.26           0.117 
#>  7 1       <NA>                 3.51            1.71           0.317 
#>  8 1189    <NA>                 4.33            2.58           0.162 
#>  9 30      <NA>                 4.86            2.82           0.277 
#> 10 8       <NA>                 4.56            1.76           0.173 
#> # ℹ 1,237 more rows
#> # ℹ 149 more variables: slope_lumped_max <dbl>, LC_1_lumped_prop <dbl>,
#> #   LC_2_lumped_prop <dbl>, LC_3_lumped_prop <dbl>, LC_4_lumped_prop <dbl>,
#> #   LC_5_lumped_prop <dbl>, LC_6_lumped_prop <dbl>, LC_7_lumped_prop <dbl>,
#> #   GEO_NAME_CZfg_lumped_prop <dbl>, GEO_NAME_CZbg_lumped_prop <dbl>,
#> #   GEO_NAME_CZam_lumped_prop <dbl>, GEO_NAME_Km_lumped_prop <dbl>,
#> #   GEO_NAME_CZg_lumped_prop <dbl>, GEO_NAME_CZve_lumped_prop <dbl>, …
```

And finally, we can predict across the landscape. We’ll use the range of
quantile predictions to estimate uncertainty in the model predictions.
The final map we produce here shows sampled points at their measured
value, stream segments are coloured according to their predicted values,
and the width of the stream segment corresponds to the uncertainty in
the prediction.

``` r
prediction_tbl <- tibble(
  link_id = prediction_data$link_id
) %>%
  bind_cols(
    predict(
      final_model,
      data = bake(prep(recip), new_data = prediction_data),
      type = "quantiles",
      quantiles = c(0.25, 0.5, 0.75)
    )$predictions %>%
      as_tibble() %>%
      setNames(c("p25", "p50", "p75"))
  ) %>%
  mutate(
    `Uncertainty` = p75 - p25,
    `Predicted` = p50
  )

prediction_tbl
#> # A tibble: 1,247 × 6
#>    link_id   p25   p50   p75 Uncertainty Predicted
#>    <chr>   <dbl> <dbl> <dbl>       <dbl>     <dbl>
#>  1 5           1   4    7           6          4  
#>  2 4           3   4    6.75        3.75       4  
#>  3 1191        1   2    4           3          2  
#>  4 1193        1   2.5  4           3          2.5
#>  5 1194        2   3    6           4          3  
#>  6 1196        2   3    8           6          3  
#>  7 1           1   3    8           7          3  
#>  8 1189        4   7    9           5          7  
#>  9 30          3   4    8           5          4  
#> 10 8           2   4    7           5          4  
#> # ℹ 1,237 more rows

# Since we only have predictions for entire stream segments
# This will merge and breaks in stream lines
Streams <- read_sf(hydro_out$outfile, "stream_lines") %>%
  mutate(link_id = floor(link_id)) %>%
  group_by(link_id) %>%
  summarize(geom = sf::st_union(geom)) %>%
  ungroup() %>%
  mutate(link_id = as.character(link_id))

Streams <- Streams %>%
  left_join(prediction_tbl)

Points <- read_sf(hydro_out$outfile, "snapped_points") %>%
  mutate(link_id = as.character(link_id)) %>%
  left_join(response_table %>% select(-link_id)) %>%
  filter(!is.na(link_id)) %>%
  mutate(Observed = value)

tm_shape(Streams) +
  tm_lines(
    col = "Predicted",
    col.scale = tm_scale_intervals(
      values = "viridis",
      breaks = c(0, 2, 4, 6, 8, 10)
    ),
    lwd = "Uncertainty",
    lwd.scale = tm_scale_continuous(values.scale = 3) # numeric multiplier moved into values.scale
  ) +
  tm_shape(Points) +
  tm_dots(
    fill = "Observed",
    fill.scale = tm_scale_intervals(
      values = "viridis",
      breaks = c(0, 2, 4, 6, 8, 10)
    ),
    size = 0.75
  ) +
  tm_layout(legend.outside = TRUE)
```

<img src="man/figures/README-unnamed-chunk-29-1.png" alt="" width="100%" />

We can also summarize the percent of stream lengths that fall within
predicted value classes:

``` r
Streams %>%
  mutate(strm_len = as.numeric(st_length(geom))) %>%
  as_tibble() %>%
  drop_na() %>%
  mutate(
    `Prediction Groups` = cut(
      Predicted,
      breaks = c(0, 2, 4, 6, 8, 10),
      include.lowest = TRUE
    )
  ) %>%
  mutate(total_strm_len = sum(strm_len)) %>%
  group_by(`Prediction Groups`) %>%
  summarize(
    `% of Total Stream Length` = (sum(strm_len) / total_strm_len[[1]] * 100)
  ) %>%
  distinct() %>%
  ggplot(aes(
    x = "",
    y = `% of Total Stream Length`,
    fill = `Prediction Groups`
  )) +
  geom_bar(width = 1, stat = "identity") +
  coord_polar("y", start = 0) +
  scale_fill_viridis_d() +
  theme_bw()
```

<img src="man/figures/README-unnamed-chunk-30-1.png" alt="" width="100%" />

Next we will explore the final model in more detail. The
[DALEX](https://github.com/ModelOriented/DALEX) package is a great tool
for evaluating machine learning models. A supplemental ebook is
available with great detailed examples and explanations of all the
features available in this package ([Biecek and Burzykowski,
2020](https://ema.drwhy.ai/)).

``` r
# install.packages("DALEX)
library(DALEX)

# Prepare some datasets using the tidymodels recipe we specified for the model.
# We will prepare a full dataset to allow inferences about the full study region,
# as well as some spatial subsets to explore things more locally.

# Full dataset
final_data <- bake(prep(recip, comb_data), comb_data)

# One of the spatial validation folds in the upper stream
subset1_data <- assessment(cv_strats$spatial$splits[[1]])
subset1_data <- bake(prep(recip, comb_data), subset1_data)

# One of the spatial validation folds in the lower stream
subset2_data <- assessment(cv_strats$spatial$splits[[3]])
subset2_data <- bake(prep(recip, comb_data), subset2_data)

# Create some explainer objects
explainer_full <- explain(
  final_model,
  data = final_data %>% select(-value),
  y = final_data %>% select(value),
  label = "Full-Dataset"
)
#> Preparation of a new explainer is initiated
#>   -> model label       :  Full-Dataset 
#>   -> data              :  60  rows  123  cols 
#>   -> data              :  tibble converted into a data.frame 
#>   -> target variable   :  Argument 'y' was a data frame. Converted to a vector. (  WARNING  )
#>   -> target variable   :  60  values 
#>   -> predict function  :  yhat.ranger  will be used (  default  )
#>   -> predicted values  :  No value for predict function target column. (  default  )
#>   -> model_info        :  package ranger , ver. 0.18.0 , task regression (  default  ) 
#>   -> predicted values  :  numerical, min =  1.295006 , mean =  4.55618 , max =  8.541812  
#>   -> residual function :  difference between y and yhat (  default  )
#>   -> residuals         :  numerical, min =  -2.208769 , mean =  0.01048684 , max =  2.214866  
#>   A new explainer has been created!

explainer_sub1 <- explain(
  final_model,
  data = subset1_data %>% select(-value),
  y = subset1_data %>% select(value),
  label = "Subset 1"
)
#> Preparation of a new explainer is initiated
#>   -> model label       :  Subset 1 
#>   -> data              :  9  rows  123  cols 
#>   -> data              :  tibble converted into a data.frame 
#>   -> target variable   :  Argument 'y' was a data frame. Converted to a vector. (  WARNING  )
#>   -> target variable   :  9  values 
#>   -> predict function  :  yhat.ranger  will be used (  default  )
#>   -> predicted values  :  No value for predict function target column. (  default  )
#>   -> model_info        :  package ranger , ver. 0.18.0 , task regression (  default  ) 
#>   -> predicted values  :  numerical, min =  1.295006 , mean =  2.954155 , max =  6.173635  
#>   -> residual function :  difference between y and yhat (  default  )
#>   -> residuals         :  numerical, min =  -1.08043 , mean =  -0.06526649 , max =  2.068815  
#>   A new explainer has been created!

explainer_sub2 <- explain(
  final_model,
  data = subset2_data %>% select(-value),
  y = subset2_data %>% select(value),
  label = "Subset 2"
)
#> Preparation of a new explainer is initiated
#>   -> model label       :  Subset 2 
#>   -> data              :  21  rows  123  cols 
#>   -> data              :  tibble converted into a data.frame 
#>   -> target variable   :  Argument 'y' was a data frame. Converted to a vector. (  WARNING  )
#>   -> target variable   :  21  values 
#>   -> predict function  :  yhat.ranger  will be used (  default  )
#>   -> predicted values  :  No value for predict function target column. (  default  )
#>   -> model_info        :  package ranger , ver. 0.18.0 , task regression (  default  ) 
#>   -> predicted values  :  numerical, min =  1.804297 , mean =  5.519233 , max =  8.081591  
#>   -> residual function :  difference between y and yhat (  default  )
#>   -> residuals         :  numerical, min =  -2.208769 , mean =  0.1950528 , max =  2.126597  
#>   A new explainer has been created!

explainer_list <- list(
  `Full-Dataset` = explainer_full,
  `Subset 1` = explainer_sub1,
  `Subset 2` = explainer_sub2
)

imp_full <- lapply(explainer_list, feature_importance, B = 100, type = "ratio")
# Setting type = "ratio" means variable importance

plot(
  imp_full,
  max_vars = 7, # just show the top 7 predictors for each model
  bar_width = 4
)
```

<img src="man/figures/README-unnamed-chunk-31-1.png" alt="" width="100%" />

The above plots show the relative importance of individual predictor
variables expressed as a percent loss in model accuracy (measured as
RMSE) when that variable is permuted. A greater loss in predictive
accuracy implies that variable is more important in model accuracy.

As we expect, the relative importance of predictors varies depending on
the region we are investigating. However, with this many predictors, it
is difficult to make confident statements about the overall importance
of broader groups of predictors (i.e., the relative importance of
Land-cover overall vs geology; or the relative importance of local
affects measured through HAIFLO vs upstream effects measured through
HAIFLS). We can make these inferences by defining predictor groups.

``` r
# Define predictor variable groups
predictor_groups <- list(
  Autocorrelation = colnames(final_data)[grepl(
    "Prop_catch_",
    colnames(final_data)
  )],
  Landcover = colnames(final_data)[grepl("^LC_", colnames(final_data))],
  Geology = colnames(final_data)[grepl("^GEO_NAME_", colnames(final_data))],
  Slope = colnames(final_data)[grepl("^slope_", colnames(final_data))]
)

weighting_groups <- list(
  `lumped` = colnames(final_data)[grepl("lumped", colnames(final_data))],
  `iFLS` = colnames(final_data)[grepl("_iFLS", colnames(final_data))],
  `iFLO` = colnames(final_data)[grepl("_iFLO", colnames(final_data))],
  `HAiFLS` = colnames(final_data)[grepl("HAiFLS", colnames(final_data))],
  `HAiFLO` = colnames(final_data)[grepl("HAiFLO", colnames(final_data))]
)

imp_pred_gp <- map(
  explainer_list,
  ~ feature_importance(
    .,
    label = paste0(.$label, " Predictor Groups"),
    B = 100,
    variable_groups = predictor_groups,
    type = "ratio"
  )
)

imp_weighting_gp <- map(
  explainer_list,
  ~ feature_importance(
    .,
    label = paste0(.$label, " Weighting Groups"),
    B = 100,
    variable_groups = weighting_groups,
    type = "ratio"
  )
)

# install.packages("cowplot")

cowplot::plot_grid(
  plot(imp_pred_gp, bar_width = 7, title = NULL, subtitle = ""),
  plot(imp_weighting_gp, bar_width = 7, title = NULL, subtitle = ""),
  ncol = 2
)
```

<img src="man/figures/README-unnamed-chunk-32-1.png" alt="" width="100%" />

These plots show the relative importance of different predictors and
weighting schemes for the three subsets of data.

There are many more ways to explore model results with the DALEX
package, but we’ll leave that for you to explore.

[Back to top](#1-introduction)

### 7.2 Spatial stream network model with SSN2

Spatial stream network (SSN) models (Ver Hoef and Peterson 2010) account
for the autocorrelation of sites along the stream network directly,
through covariances that follow flow (tail-up) and in-stream distance
(tail-down). `ihydro_to_ssn()` converts an ***ihydro*** stream network
into an `SSN` object with the ***SSNbler*** workflow (Peterson ***et
al.*** 2024), ready for the ***SSN2*** package (Dumelle ***et al.***
2024).

Observed and prediction sites are given as tables with a `link_id`
column (e.g. the output of `fasttrib_points()`). They are placed at the
downstream end of their stream link. Tail-up weights are based on
upstream catchment area (`afvArea`).

``` r
# install.packages("SSN2")
library(SSN2)

# Observed sites: the response joined to the attributes of the sampling points
obs <- response_table %>%
  left_join(
    final_attributes %>% mutate(site_id = as.character(site_id)),
    by = c("site_id", "link_id")
  )

# Prediction sites: every other reach, with the attributes from section 6.3
pred <- final_attributes_all %>%
  filter(is.na(site_id))

ssn_obj <- ihydro_to_ssn(
  ihydro_obj = hydro_out,
  obs = obs,
  pred = pred,
  lsn_path = file.path(ex_loc, "lsn"), # SSNbler working files
  ssn_path = file.path(ex_loc, "ihydro.ssn"),
  verbose = FALSE
)

ssn_obj
#> Object of class SSN
#> 
#> Object includes observations on 105 variables across 60 sites within the bounding box
#>   xmin   ymin   xmax   ymax 
#> 630030 215000 645000 228470 
#> 
#> Object also includes 1 set of prediction points with 1187 locations
#> 
#> Variable names are (found using ssn_names(object)):
#> $obs
#>   [1] "rid"                         "pid"                        
#>   [3] "link_id"                     "site_id"                    
#>   [5] "value"                       "slope_lumped_mean"          
#>   [7] "slope_lumped_sd"             "slope_lumped_min"           
#>   [9] "slope_lumped_max"            "LC_1_lumped_prop"           
#>  [11] "LC_2_lumped_prop"            "LC_3_lumped_prop"           
#>  [13] "LC_4_lumped_prop"            "LC_5_lumped_prop"           
#>  [15] "LC_6_lumped_prop"            "LC_7_lumped_prop"           
#>  [17] "GEO_NAME_CZfg_lumped_prop"   "GEO_NAME_CZbg_lumped_prop"  
#>  [19] "GEO_NAME_CZam_lumped_prop"   "GEO_NAME_Km_lumped_prop"    
#>  [21] "GEO_NAME_CZg_lumped_prop"    "GEO_NAME_CZve_lumped_prop"  
#>  [23] "GEO_NAME_CZig_lumped_prop"   "GEO_NAME_CZlg_lumped_prop"  
#>  [25] "pontsrc_pontsrc_lumped_prop" "slope_iFLS_mean"            
#>  [27] "slope_iFLS_sd"               "LC_1_iFLS_prop"             
#>  [29] "LC_2_iFLS_prop"              "LC_3_iFLS_prop"             
#>  [31] "LC_4_iFLS_prop"              "LC_5_iFLS_prop"             
#>  [33] "LC_6_iFLS_prop"              "LC_7_iFLS_prop"             
#>  [35] "GEO_NAME_CZfg_iFLS_prop"     "GEO_NAME_CZbg_iFLS_prop"    
#>  [37] "GEO_NAME_CZam_iFLS_prop"     "GEO_NAME_Km_iFLS_prop"      
#>  [39] "GEO_NAME_CZg_iFLS_prop"      "GEO_NAME_CZve_iFLS_prop"    
#>  [41] "GEO_NAME_CZig_iFLS_prop"     "GEO_NAME_CZlg_iFLS_prop"    
#>  [43] "pontsrc_pontsrc_iFLS_prop"   "slope_iFLO_mean"            
#>  [45] "slope_iFLO_sd"               "LC_1_iFLO_prop"             
#>  [47] "LC_2_iFLO_prop"              "LC_3_iFLO_prop"             
#>  [49] "LC_4_iFLO_prop"              "LC_5_iFLO_prop"             
#>  [51] "LC_6_iFLO_prop"              "LC_7_iFLO_prop"             
#>  [53] "GEO_NAME_CZfg_iFLO_prop"     "GEO_NAME_CZbg_iFLO_prop"    
#>  [55] "GEO_NAME_CZam_iFLO_prop"     "GEO_NAME_Km_iFLO_prop"      
#>  [57] "GEO_NAME_CZg_iFLO_prop"      "GEO_NAME_CZve_iFLO_prop"    
#>  [59] "GEO_NAME_CZig_iFLO_prop"     "GEO_NAME_CZlg_iFLO_prop"    
#>  [61] "pontsrc_pontsrc_iFLO_prop"   "slope_HAiFLO_mean"          
#>  [63] "slope_HAiFLO_sd"             "LC_1_HAiFLO_prop"           
#>  [65] "LC_2_HAiFLO_prop"            "LC_3_HAiFLO_prop"           
#>  [67] "LC_4_HAiFLO_prop"            "LC_5_HAiFLO_prop"           
#>  [69] "LC_6_HAiFLO_prop"            "LC_7_HAiFLO_prop"           
#>  [71] "GEO_NAME_CZfg_HAiFLO_prop"   "GEO_NAME_CZbg_HAiFLO_prop"  
#>  [73] "GEO_NAME_CZam_HAiFLO_prop"   "GEO_NAME_Km_HAiFLO_prop"    
#>  [75] "GEO_NAME_CZg_HAiFLO_prop"    "GEO_NAME_CZve_HAiFLO_prop"  
#>  [77] "GEO_NAME_CZig_HAiFLO_prop"   "GEO_NAME_CZlg_HAiFLO_prop"  
#>  [79] "pontsrc_pontsrc_HAiFLO_prop" "slope_HAiFLS_mean"          
#>  [81] "slope_HAiFLS_sd"             "LC_1_HAiFLS_prop"           
#>  [83] "LC_2_HAiFLS_prop"            "LC_3_HAiFLS_prop"           
#>  [85] "LC_4_HAiFLS_prop"            "LC_5_HAiFLS_prop"           
#>  [87] "LC_6_HAiFLS_prop"            "LC_7_HAiFLS_prop"           
#>  [89] "GEO_NAME_CZfg_HAiFLS_prop"   "GEO_NAME_CZbg_HAiFLS_prop"  
#>  [91] "GEO_NAME_CZam_HAiFLS_prop"   "GEO_NAME_Km_HAiFLS_prop"    
#>  [93] "GEO_NAME_CZg_HAiFLS_prop"    "GEO_NAME_CZve_HAiFLS_prop"  
#>  [95] "GEO_NAME_CZig_HAiFLS_prop"   "GEO_NAME_CZlg_HAiFLS_prop"  
#>  [97] "pontsrc_pontsrc_HAiFLS_prop" "ratio"                      
#>  [99] "snapdist"                    "upDist"                     
#> [101] "afvArea"                     "locID"                      
#> [103] "netID"                       "geom"                       
#> [105] "netgeom"                    
#> 
#> $pred
#>   [1] "rid"                         "pid"                        
#>   [3] "link_id"                     "site_id"                    
#>   [5] "slope_lumped_mean"           "slope_lumped_sd"            
#>   [7] "slope_lumped_min"            "slope_lumped_max"           
#>   [9] "LC_1_lumped_prop"            "LC_2_lumped_prop"           
#>  [11] "LC_3_lumped_prop"            "LC_4_lumped_prop"           
#>  [13] "LC_5_lumped_prop"            "LC_6_lumped_prop"           
#>  [15] "LC_7_lumped_prop"            "GEO_NAME_CZfg_lumped_prop"  
#>  [17] "GEO_NAME_CZbg_lumped_prop"   "GEO_NAME_CZam_lumped_prop"  
#>  [19] "GEO_NAME_Km_lumped_prop"     "GEO_NAME_CZg_lumped_prop"   
#>  [21] "GEO_NAME_CZve_lumped_prop"   "GEO_NAME_CZig_lumped_prop"  
#>  [23] "GEO_NAME_CZlg_lumped_prop"   "pontsrc_pontsrc_lumped_prop"
#>  [25] "slope_iFLS_mean"             "slope_iFLS_sd"              
#>  [27] "LC_1_iFLS_prop"              "LC_2_iFLS_prop"             
#>  [29] "LC_3_iFLS_prop"              "LC_4_iFLS_prop"             
#>  [31] "LC_5_iFLS_prop"              "LC_6_iFLS_prop"             
#>  [33] "LC_7_iFLS_prop"              "GEO_NAME_CZfg_iFLS_prop"    
#>  [35] "GEO_NAME_CZbg_iFLS_prop"     "GEO_NAME_CZam_iFLS_prop"    
#>  [37] "GEO_NAME_Km_iFLS_prop"       "GEO_NAME_CZg_iFLS_prop"     
#>  [39] "GEO_NAME_CZve_iFLS_prop"     "GEO_NAME_CZig_iFLS_prop"    
#>  [41] "GEO_NAME_CZlg_iFLS_prop"     "pontsrc_pontsrc_iFLS_prop"  
#>  [43] "slope_iFLO_mean"             "slope_iFLO_sd"              
#>  [45] "LC_1_iFLO_prop"              "LC_2_iFLO_prop"             
#>  [47] "LC_3_iFLO_prop"              "LC_4_iFLO_prop"             
#>  [49] "LC_5_iFLO_prop"              "LC_6_iFLO_prop"             
#>  [51] "LC_7_iFLO_prop"              "GEO_NAME_CZfg_iFLO_prop"    
#>  [53] "GEO_NAME_CZbg_iFLO_prop"     "GEO_NAME_CZam_iFLO_prop"    
#>  [55] "GEO_NAME_Km_iFLO_prop"       "GEO_NAME_CZg_iFLO_prop"     
#>  [57] "GEO_NAME_CZve_iFLO_prop"     "GEO_NAME_CZig_iFLO_prop"    
#>  [59] "GEO_NAME_CZlg_iFLO_prop"     "pontsrc_pontsrc_iFLO_prop"  
#>  [61] "slope_HAiFLO_mean"           "slope_HAiFLO_sd"            
#>  [63] "LC_1_HAiFLO_prop"            "LC_2_HAiFLO_prop"           
#>  [65] "LC_3_HAiFLO_prop"            "LC_4_HAiFLO_prop"           
#>  [67] "LC_5_HAiFLO_prop"            "LC_6_HAiFLO_prop"           
#>  [69] "LC_7_HAiFLO_prop"            "GEO_NAME_CZfg_HAiFLO_prop"  
#>  [71] "GEO_NAME_CZbg_HAiFLO_prop"   "GEO_NAME_CZam_HAiFLO_prop"  
#>  [73] "GEO_NAME_Km_HAiFLO_prop"     "GEO_NAME_CZg_HAiFLO_prop"   
#>  [75] "GEO_NAME_CZve_HAiFLO_prop"   "GEO_NAME_CZig_HAiFLO_prop"  
#>  [77] "GEO_NAME_CZlg_HAiFLO_prop"   "pontsrc_pontsrc_HAiFLO_prop"
#>  [79] "slope_HAiFLS_mean"           "slope_HAiFLS_sd"            
#>  [81] "LC_1_HAiFLS_prop"            "LC_2_HAiFLS_prop"           
#>  [83] "LC_3_HAiFLS_prop"            "LC_4_HAiFLS_prop"           
#>  [85] "LC_5_HAiFLS_prop"            "LC_6_HAiFLS_prop"           
#>  [87] "LC_7_HAiFLS_prop"            "GEO_NAME_CZfg_HAiFLS_prop"  
#>  [89] "GEO_NAME_CZbg_HAiFLS_prop"   "GEO_NAME_CZam_HAiFLS_prop"  
#>  [91] "GEO_NAME_Km_HAiFLS_prop"     "GEO_NAME_CZg_HAiFLS_prop"   
#>  [93] "GEO_NAME_CZve_HAiFLS_prop"   "GEO_NAME_CZig_HAiFLS_prop"  
#>  [95] "GEO_NAME_CZlg_HAiFLS_prop"   "pontsrc_pontsrc_HAiFLS_prop"
#>  [97] "ratio"                       "snapdist"                   
#>  [99] "upDist"                      "afvArea"                    
#> [101] "locID"                       "netID"                      
#> [103] "geom"                        "netgeom"

# Hydrologic distance matrices between observed and prediction sites
ssn_create_distmat(ssn_obj, predpts = "pred", overwrite = TRUE)

# A tail-up (flow-connected) and Euclidean covariance, weighted by catchment area
ssn_mod <- ssn_lm(
  value ~ slope_lumped_mean + LC_5_HAiFLO_prop,
  ssn.object = ssn_obj,
  tailup_type = "exponential",
  taildown_type = "none",
  euclid_type = "exponential",
  additive = "afvArea"
)

summary(ssn_mod)
#> 
#> Call:
#> ssn_lm(formula = value ~ slope_lumped_mean + LC_5_HAiFLO_prop, 
#>     ssn.object = ssn_obj, tailup_type = "exponential", taildown_type = "none", 
#>     euclid_type = "exponential", additive = "afvArea")
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -5.0489 -2.2965 -0.1805  2.2601  5.8436 
#> 
#> Coefficients (fixed):
#>                     Estimate Std. Error         df t value Pr(>|t|)  
#> (Intercept)        4.0945587 21.9720853  0.0004128   0.186   0.9988  
#> slope_lumped_mean  0.6980617  0.3970874 47.6862358   1.758   0.0852 .
#> LC_5_HAiFLO_prop  -3.4587292  1.2972992 43.8370241  -2.666   0.0107 *
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Pseudo R-squared: 0.1574
#> 
#> Coefficients (covariance):
#>               Effect     Parameter   Estimate
#>   tailup exponential  de (parsill)  3.870e+00
#>   tailup exponential         range  6.889e+03
#>   euclid exponential  de (parsill)  4.808e+02
#>   euclid exponential         range  7.800e+06
#>               nugget        nugget  3.880e+00

# Share of the variance explained by the covariates and each covariance
varcomp(ssn_mod)
#> # A tibble: 5 × 2
#>   varcomp            proportion
#>   <chr>                   <dbl>
#> 1 Covariates (PR-sq)    0.157  
#> 2 tailup_de             0.00667
#> 3 taildown_de           0      
#> 4 euclid_de             0.829  
#> 5 nugget                0.00669

# Leave-one-out cross-validation
loocv(ssn_mod)
#> # A tibble: 1 × 10
#>     bias std.bias  MSPE RMSPE std.MSPE   RAV  cor2 cover.80 cover.90 cover.95
#>    <dbl>    <dbl> <dbl> <dbl>    <dbl> <dbl> <dbl>    <dbl>    <dbl>    <dbl>
#> 1 0.0541  0.00956  7.29  2.70    0.984  2.75 0.224    0.783    0.917    0.967
```

Predictions to every reach without a sampling point:

``` r
ssn_pred <- augment(ssn_mod, newdata = "pred")

tm_shape(ssn_obj$edges) +
  tm_lines(col = "grey60", lwd = 1) +
  tm_shape(ssn_pred) +
  tm_dots(
    fill = ".fitted",
    fill.scale = tm_scale_continuous(values = "viridis"),
    fill.legend = tm_legend(title = "Predicted value"),
    size = 0.3
  ) +
  tm_shape(ssn_obj$obs) +
  tm_dots(
    fill = "value",
    fill.scale = tm_scale_continuous(values = "viridis"),
    fill.legend = tm_legend_hide(),
    shape = 24,
    size = 0.6
  )
```

<img src="man/figures/README-unnamed-chunk-34-1.png" alt="" width="100%" />

[Back to top](#1-introduction)

## 8 References

Dumelle, M., Peterson, E., Ver Hoef, J.M., Pearse, A., & Isaak, D.
(2024). SSN2: The next generation of spatial stream network modeling in
R. Journal of Open Source Software, 9(99), 6389.
<https://doi.org/10.21105/joss.06389>

Kielstra, B., Mackereth, R., Melles, S., & Emilson E. (2021).
hydroweight: Inverse distance-weighted rasters and landscape attributes
(v1.0.0). Zenodo. <https://doi.org/10.5281/zenodo.4728559>

Lindsay, J.B. (2016). Whitebox GAT: A case study in geomorphometric
analysis. Computers & Geosciences, 95: 75-84.
<https://doi.org/10.1016/j.cageo.2016.07.003>

Peterson, E. E., Sheldon, F., Darnell, R., Bunn, S. E., & Harch, B. D.
(2011). A comparison of spatially explicit landscape representation
methods and their relationship to stream condition. Freshwater Biology,
56(3), 590–610. <https://doi.org/10.1111/j.1365-2427.2010.02507.x>

Peterson, E., Dumelle, M., Pearse, A., Teleki, D., & Ver Hoef, J.M.
(2024). SSNbler: Assemble SSN objects in R. R package.
<https://CRAN.R-project.org/package=SSNbler>

Przemyslaw Biecek and Tomasz Burzykowski. (2020). Explanatory Model
Analysis. <https://pbiecek.github.io/ema/>

R Core Team (2022). R: A language and environment for statistical
computing. R Foundation for Statistical Computing, Vienna, Austria.
<https://www.R-project.org/>

Ver Hoef, J.M., & Peterson, E.E. (2010). A moving average approach for
spatial statistical models of stream networks. Journal of the American
Statistical Association, 105(489), 6–18.
<https://doi.org/10.1198/jasa.2009.ap08248>

Wickham, H., Bryan, J. (2021). R Packages. 2nd edition.
<https://r-pkgs.org/>.

Wu, Q. (2020). whitebox: ‘WhiteboxTools’ R Frontend. R package version
1.4.0. <https://github.com/giswqs/whiteboxR>

Zimmerman, Dale L., and Jay M. Ver Hoef. (2017).”The Torgegram for
fluvial variography: characterizing spatial dependence on stream
networks. Journal of Computational and Graphical Statistics 26.2
253-264. <https://doi.org/10.1080/10618600.2016.1247006>

[Back to top](#1-introduction)
