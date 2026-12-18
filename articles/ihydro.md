# Get started with ihydro

Aquatic environmental scientists often relate landscape features to
responses observed in streams, rivers and lakes (fish size, water
temperature, invertebrate community composition, …). The workflow behind
these studies is long: describe how water flows over the landscape,
extract and attribute the stream network, insert the sampling sites into
it, delineate their catchments, summarise the landscape over those
catchments, and describe how sites relate to each other along the
network.

**ihydro** covers all of these steps. This article runs the whole
workflow on the example data; each step has its own article with the
details.

| Step | Functions | Details |
|----|----|----|
| [Stream network and sampling sites](#the-stream-network) | [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md) | [`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md), [`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md) |
| [Catchments](#catchments) | [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md) | [`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md) |
| [Distances between sites](#distances-and-shared-catchments) | [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md), [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md) | [`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md) |
| [Landscape attributes](#landscape-attributes) | [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md), [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md) | [`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md) |
| [Models](#models) | [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md), [`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md), [`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md) | the *Modelling* article, [`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md) |

## Installation

**ihydro** is installed from GitHub, and uses
[WhiteboxTools](https://www.whiteboxgeo.com/) through the
[whitebox](https://github.com/opengeos/whiteboxR) package:

``` r

# install.packages("remotes")
remotes::install_github("p-schaefer/ihydro")

# Install the WhiteboxTools binary once
whitebox::install_whitebox()
# or, if it is already installed elsewhere:
# whitebox::wbt_init(exe_path = "/path/to/whitebox_tools")
```

## Setup

The package ships with example data from
[openSTARS](https://github.com/MiKatt/openSTARS): a 30 m DEM, a mapped
stream network, sampling sites with a measured `value`, and land use,
geology and point-source layers.

``` r

library(ihydro)
library(dplyr)
library(sf)
library(terra)
library(tmap)

tmap_options(component.autoscale = FALSE)

# Most ihydro functions run in parallel through the future package
future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_get_started")
dir.create(ex_loc, showWarnings = FALSE)

toy_dem <- ex_data("elev_ned_30m.tif")
sites <- ex_data("sites_nc.shp")
```

## The stream network

[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
runs the hydrology workflow in one call:

1.  it conditions the DEM (here burning in the mapped streams and
    breaching depressions), and computes D8 flow direction and
    accumulation;
2.  it extracts the streams where flow accumulation passes `threshold`
    cells, splits them into reaches (*links*, the stretch between two
    confluences), and attributes them (stream orders, slope, upstream
    channel length, …);
3.  it snaps the sampling sites to the network and splits the links and
    their subbasins at them;
4.  it builds the upstream/downstream lookups of every link and, with
    `pwise_dist = TRUE`, the pairwise distances between them.

``` r

hydro_out <- process_hydrology(
  dem = toy_dem,
  output_filename = file.path(ex_loc, "hydrology.gpkg"),
  burn_streams = ex_data("streams.shp"),
  min_length = 10,
  threshold = 100L,
  points = sites,
  site_id_col = "site_id",
  snap_distance = 250L,
  break_on_noSnap = FALSE, # drop sites further than 250 m from a stream
  pwise_dist = TRUE,
  pwise_all_links = TRUE # also flow-unconnected pairs
)

hydro_out
#> <ihydro> /tmp/RtmpsWbm3k/ihydro_get_started/hydrology.gpkg
#>   hydro (13):        dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (7 more)
#>   sample_points (2): original_points, snapped_points
#>   flow_path (2):     ds_flowpaths, us_flowpaths
#>   pwise_dist (2):    fcon_pwise_dist, funcon_pwise_dist
#>   meta (6):          flowdir_settings, ihydro_versions, pdist_settings, site_id_col, unnest_catchment, DEM_Extent
#> See summary() for an overview, and read_ihydro() to read a layer.
```

Everything is written to a single GeoPackage, which other software
(e.g. QGIS) can open directly. The object returned stands for that file:
printing it (as above) lists the layers of the GeoPackage by group, and
[`summary()`](https://rspatial.github.io/terra/reference/summary.html)
gives the size of the network.

``` r

summary(hydro_out)
#> <ihydro> /tmp/RtmpsWbm3k/ihydro_get_started/hydrology.gpkg (25.0 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins, flow paths, pairwise distances
#> Stream network
#>   Links              1,303
#>   Outlets            51
#>   Stream cells       13,054
#>   Stream length      458.1 km
#>   Subbasin area      199.39 km2
#>   Sampling points    60 (site_id)
```

[`plot()`](https://rspatial.github.io/terra/reference/plot.html) draws a
map of the network: the subbasins, the streams and the sampling points
over the DEM (or, with `background = "dem_accum_d8"`, over the flow
accumulation).

``` r

plot(hydro_out)
```

![](ihydro_files/figure-html/unnamed-chunk-6-1.png)

[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
lists the layers as a data frame,
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
reads any of them, and
[`as_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
reopens the file in a later session.

``` r

ihydro_layers(hydro_out)
#>            layer_name data_type    data_group
#> 1             dem_raw    Raster         hydro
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
#> 12   flowdir_settings     Table          meta
#> 13    ihydro_versions     Table          meta
#> 14     pdist_settings     Table          meta
#> 15        site_id_col     Table          meta
#> 16   unnest_catchment     Table          meta
#> 17    fcon_pwise_dist     Table    pwise_dist
#> 18  funcon_pwise_dist     Table    pwise_dist
#> 19     Subbasins_poly    Vector         hydro
#> 20       stream_lines    Vector         hydro
#> 21       stream_links    Vector         hydro
#> 22      stream_points    Vector         hydro
#> 23         DEM_Extent    Vector          meta
#> 24    original_points    Vector sample_points
#> 25     snapped_points    Vector sample_points
```

The maps in the rest of this article are made from layers read this way:

``` r

streams <- read_ihydro(hydro_out, "stream_lines")
attrs <- read_ihydro(hydro_out, "stream_links_attr")
points <- read_ihydro(hydro_out, "snapped_points")

streams <- streams |>
  left_join(attrs |> select(link_id, StOrd_Str), by = "link_id")
```

Sampling sites split the link they fall on. The new links get `link_id`
values with decimals: link `10` keeps its outlet, and `10.1`, `10.2`, …
are sites going upstream on it.

The identifiers and columns of the network (`link_id`, `trib_id`,
`uslink_id1`, `dslink_id1`, stream orders, …) are explained, with
figures, in
[`vignette("network-terms")`](https://p-schaefer.github.io/ihydro/articles/network-terms.md).

[`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md)
runs each step separately
([`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md),
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md))
and shows what it makes. To keep only the DEM streams that follow a
trusted mapped network, see
[`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md).

## Catchments

The catchment of any link or sampling site is the union of its upstream
subbasins:

``` r

catchments <- get_catchment(hydro_out, sample_points = c("1", "25", "80")) |>
  left_join(st_drop_geometry(points), by = "link_id") |> # add the site IDs
  arrange(desc(st_area(geom))) # draw nested catchments on top

tm_shape(catchments) +
  tm_polygons(
    fill = "site_id",
    fill.scale = tm_scale_categorical(values = c("#257de0", "#f47230", "#00b894")),
    fill_alpha = 0.6,
    fill.legend = tm_legend(title = "Site")
  ) +
  tm_shape(streams) +
  tm_lines(col = "grey40") +
  tm_shape(points |> filter(site_id %in% c("1", "25", "80"))) +
  tm_dots(size = 0.5, fill = "black") +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](ihydro_files/figure-html/unnamed-chunk-9-1.png)

## Distances and shared catchments

Because water flows one way, sites tend to be more alike when one is
downstream of the other (flow connected) than when they are not. Two
tables describe every pair of links:

- `fcon_pwise_dist`, flow-connected pairs: the in-stream distance from
  the upstream link down to the downstream one, and the proportion of
  the downstream link’s catchment that it shares with the upstream one;
- `funcon_pwise_dist`, flow-unconnected pairs: the summed distance from
  each link down to the confluence where they meet.

By default, links ending at a sampling site are measured from the site,
so distances between sites are exact.

``` r

fcon <- read_ihydro(hydro_out, "fcon_pwise_dist")
head(fcon)
#> # A tibble: 6 × 6
#>   origin destination directed_path_length prop_shared_catchment
#>   <chr>  <chr>                      <dbl>                 <dbl>
#> 1 1      1                             0                  1    
#> 2 10     10                            0                  1    
#> 3 10     1241                        516.                 0.127
#> 4 100    100                           0                  1    
#> 5 100    1172                        172.                 0.296
#> 6 100    1162                        564.                 0.124
#> # ℹ 2 more variables: prop_shared_logcatchment <dbl>,
#> #   undirected_path_length <dbl>
```

The in-stream distance and the shared catchment from site `1` to every
link downstream of it:

``` r

site_1 <- points |> filter(site_id == "1")
from_site_1 <- streams |>
  inner_join(fcon |> filter(origin == site_1$link_id), by = c("link_id" = "destination"))

dist_map <- function(col, title) {
  tm_shape(streams) +
    tm_lines(col = "grey85") +
    tm_shape(from_site_1) +
    tm_lines(
      col = col,
      col.scale = tm_scale_continuous(values = "viridis"),
      col.legend = tm_legend(title = title),
      lwd = 2.5
    ) +
    tm_shape(site_1) +
    tm_dots(size = 0.5, fill = "#f47230", col = "black") +
    tm_layout(frame = FALSE, legend.outside = TRUE, legend.outside.position = "right")
}

tmap_arrange(
  dist_map("directed_path_length", "Distance (m)"),
  dist_map("prop_shared_catchment", "Shared catchment"),
  ncol = 1
)
```

![](ihydro_files/figure-html/unnamed-chunk-11-1.png)

The shared catchment drops quickly as tributaries join, even where the
distance is short.
[`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md)
covers the tables in detail, distance matrices among sites, and how
responses vary with distance.

## Landscape attributes

Layers of interest are the landscape features to relate to the
responses: here land use, geology, point sources of pollution, and
slope.
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
projects and resamples them to the DEM, and splits each categorical
layer into one raster per class.

``` r

ex_data("landuse_r.tif") |>
  setNames("LC") |>
  writeRaster(file.path(ex_loc, "LC.tif"), overwrite = TRUE)

ex_data("pointsources.shp") |>
  st_as_sf() |>
  mutate(pointsource = "pontsrc") |>
  st_buffer(60) |>
  write_sf(file.path(ex_loc, "pointsources.shp"))

writeRaster(toy_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)
whitebox::wbt_slope(
  dem = file.path(ex_loc, "toy_dem.tif"),
  output = file.path(ex_loc, "slope.tif")
)

loi <- process_loi(
  dem = toy_dem,
  num_inputs = list(slope = file.path(ex_loc, "slope.tif")),
  cat_inputs = list(
    landcover = file.path(ex_loc, "LC.tif"),
    geology = ex_data("geology.shp"),
    pointsources = file.path(ex_loc, "pointsources.shp")
  ),
  variable_names = list(geology = "GEO_NAME", pointsources = "pontsrc"),
  output_filename = file.path(ex_loc, "loi.gpkg")
)

ihydro_layers(loi)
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
#> 18 ihydro_versions     Table       meta
#> 19        loi_meta     Table       meta
#> 20      DEM_Extent    Vector       meta
```

[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
summarises every layer over the catchment of every site, lumped (every
cell counts equally) and with the inverse-distance weighting schemes of
**hydroweight** (Kielstra *et al.* 2021), which give more weight to
cells near the streams (iFLS, HAiFLS) or near the site (iFLO, HAiFLO):

``` r

site_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "site_attributes.csv"),
  loi_file = loi$outfile,
  sample_points = points$site_id,
  weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  loi_numeric_stats = c("mean", "sd")
)

site_attributes |>
  select(site_id, link_id, starts_with("slope_"))
#> # A tibble: 60 × 12
#>    site_id link_id slope_lumped_mean slope_lumped_sd slope_iFLS_mean
#>    <chr>   <chr>               <dbl>           <dbl>           <dbl>
#>  1 41      1159.1               2.38            1.57            2.42
#>  2 1       1137.1               2.95            1.47            3.00
#>  3 62      104.1                3.18            1.82            3.26
#>  4 32      1124.1               2.65            1.49            2.69
#>  5 26      148.1                2.83            1.35            2.89
#>  6 4       1122.1               3.34            1.76            3.39
#>  7 43      1101.1               2.90            1.67            2.92
#>  8 63      177.1                4.87            2.25            5.04
#>  9 7       1086.1               2.74            1.77            2.82
#> 10 5       1082.1               2.51            1.61            2.55
#> # ℹ 50 more rows
#> # ℹ 7 more variables: slope_iFLS_sd <dbl>, slope_HAiFLS_mean <dbl>,
#> #   slope_HAiFLS_sd <dbl>, slope_iFLO_mean <dbl>, slope_iFLO_sd <dbl>,
#> #   slope_HAiFLO_mean <dbl>, slope_HAiFLO_sd <dbl>
```

Columns are named `<layer>_<scheme>_<statistic>`; categorical layers
give the (weighted) proportion of the catchment they cover (`_prop`).

Leaving `sample_points` and `link_id` as `NULL` summarises the catchment
of every link, for predictions across the landscape:

``` r

reach_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "reach_attributes.csv"),
  loi_file = loi$outfile,
  weighting_scheme = c("lumped", "HAiFLO"),
  loi_numeric_stats = "mean"
)

streams |>
  left_join(reach_attributes |> select(link_id, slope_lumped_mean, slope_HAiFLO_mean), by = "link_id") |>
  tm_shape() +
  tm_lines(
    col = c("slope_lumped_mean", "slope_HAiFLO_mean"),
    col.scale = tm_scale_continuous(values = "brewer.yl_or_rd"),
    col.free = FALSE,
    col.legend = tm_legend(title = "Mean slope\n(degrees)"),
    lwd = 1.5
  ) +
  tm_facets(ncol = 2) +
  tm_layout(frame = FALSE, legend.outside = TRUE, panel.labels = c("lumped", "HAiFLO"))
```

![](ihydro_files/figure-html/unnamed-chunk-14-1.png)

[`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md)
defines the weighting schemes, shows their weight surfaces, and saves
the weights with
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
for reuse.

## Models

The response, attributes and network relationships combine into a model
data set:

``` r

model_data <- sites |>
  st_as_sf() |>
  st_drop_geometry() |>
  mutate(site_id = as.character(site_id)) |>
  select(site_id, value) |>
  inner_join(site_attributes, by = "site_id")

dim(model_data)
#> [1] 60 93
```

Sites near each other on the network tend to be alike, and **ihydro**
has three ways to take that into a model:

- [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md)
  makes distance matrices between the sites, one for each stream
  network, e.g. to group neighbouring sites into the folds of a spatial
  cross-validation;
- [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
  summarises what was measured at the sites near a reach, as a predictor
  ([`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
  does so inside a tidymodels recipe, so that cross-validation folds
  cannot leak into each other);
- [`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
  turns the network and these tables into an `SSN` object for spatial
  stream network models with **SSN2**
  ([`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md)).

``` r

# the mean of the values at the other sites, weighted by exp(-distance / 2 km)
autocovariate(hydro_out, data = model_data, response = "value", range = 2000)
#> # A tibble: 60 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 1159.1  41               5.52           44            0.861
#>  2 1137.1  1                2.72           44            1.88 
#>  3 104.1   62               4.59           44            2.80 
#>  4 1124.1  32               4.35           44            2.12 
#>  5 148.1   26               4.20           44            2.21 
#>  6 1122.1  4                2.48           44            3.29 
#>  7 1101.1  43               5.94           44            1.88 
#>  8 177.1   63               4.54           44            4.19 
#>  9 1086.1  7                2.47           44            3.37 
#> 10 1082.1  5                2.57           44            2.51 
#> # ℹ 50 more rows
```

The *Modelling* article on the package website builds a random forest
with spatial cross-validation and autocovariates from these products.

## References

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

Wu, Q. (2020). whitebox: ‘WhiteboxTools’ R Frontend. R package version
1.4.0. <https://github.com/opengeos/whiteboxR>
