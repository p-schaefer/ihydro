# Building the stream network

This article goes through the hydrology workflow one step at a time:

| Step | Function | Makes |
|----|----|----|
| 1 | [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md) | conditioned DEM, D8 flow direction and accumulation, stream raster |
| 2 | [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md) | stream lines, links, points and subbasins, with sampling points inserted |
| 3 | [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md) | upstream/downstream lookups (and optionally pairwise distances) |
| 4 | [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md) | catchment polygons of any reach or sampling point |

[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
runs steps 1–3 in one call (see the end of this article).

## Setup

``` r

library(ihydro)
library(tmap)
library(terra)
library(sf)
library(dplyr)

tmap_options(component.autoscale = FALSE)

# Many ihydro functions run in parallel internally, through the future
# package, so any future backend is supported:
future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_hydrology")
dir.create(ex_loc, showWarnings = FALSE)

## Example data provided by ihydro (from openSTARS)
toy_dem <- ex_data("elev_ned_30m.tif")
sites <- ex_data("sites_nc.shp")
mapped_streams <- ex_data("streams.shp")

## Copy to ex_loc if your workflow needs files on disk
terra::writeRaster(toy_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)
terra::writeVector(sites, file.path(ex_loc, "sites.shp"), overwrite = TRUE)
```

The DEM, the mapped streams that will be burned into it, and the
sampling sites:

``` r

tm_shape(toy_dem) +
  tm_raster(
    col.scale = tm_scale_continuous(values = "brewer.greys"),
    col.legend = tm_legend(title = "Elevation (m)")
  ) +
  tm_shape(mapped_streams) +
  tm_lines(col = "#257de0", lwd = 1) +
  tm_shape(sites) +
  tm_dots(fill = "#f47230", size = 0.35, col = "black") +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-3-1.png)

## 1. Flow direction and accumulation: `process_flowdir()`

The DEM must first be conditioned so that water can flow off it:
depressions are removed by breaching or filling (`depression_corr`),
either beforehand or by
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md).

A mapped stream network can also be burned into the DEM, so that the
DEM-derived streams follow it. **ihydro** has three burning methods:

- **carving** (`burn_method = "carve"`, the default with `burn_streams`
  alone) lowers only the cells on the mapped streams, each as far as it
  needs to be for the DEM to fall all the way along them. It has no
  depth or distance to set, and what it cut is stored in the table
  `flowdir_settings`;
- the **sloped burn** (`burn_method = "slope"`, used when
  `burn_slope_dist` or `burn_slope_depth` is given) first lowers the
  ground towards the mapped streams over `burn_slope_dist` meters, by
  `burn_slope_depth` at the stream, and then carves. Both are estimated
  from the DEM and the mapped streams when they are left out;
- the **trench burn** (`burn_method = "trench"`, used when `burn_depth`
  is given) lowers the DEM by `burn_depth` along the mapped streams,
  inside a gentler slope of `burn_slope_depth` over `burn_slope_dist`
  meters.

This article uses carving, the default.

[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
reports the problems of a mapped stream layer (gaps, loops, lines
digitized the wrong way) before it is burned, and
[`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
measures how well the derived streams follow it afterwards.

By default the streams start where the flow accumulation reaches
`threshold`. To have them start where the mapped streams do, use
`stream_heads = "burn_streams"`: the streams are then the flow paths
from the upstream ends of the mapped streams, and `threshold` is not
needed.

The burning methods are compared at the end of this article, under
[Stream burning options](#stream-burning-options).

``` r

# Outputs of all functions are always saved to output_filename, but can also
# be returned in R with return_products = TRUE (this can be slow for large
# regions)
output_filename_hydro <- file.path(ex_loc, "Processed_Hydrology.gpkg")

# D8 flow direction and accumulation; streams start at a flow accumulation of
# `threshold` cells
hydro_out <- process_flowdir(
  dem = toy_dem,
  burn_streams = mapped_streams,
  min_length = 10,
  threshold = 100L,
  return_products = TRUE,
  output_filename = output_filename_hydro,
  temp_dir = NULL,
  verbose = TRUE
)

# Printing the object lists the layers in the GeoPackage
hydro_out
#> <ihydro> /tmp/RtmpTH2Ae6/ihydro_hydrology/Processed_Hydrology.gpkg
#>   hydro (7): dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (1 more)
#>   meta (3):  flowdir_settings, ihydro_versions, DEM_Extent
#> Also held in this object: dem_raw.tif, dem_final.tif, dem_d8.tif, dem_accum_d8.tif, dem_accum_d8_sca.tif, dem_streams_d8.tif, dem_streams_d8_sub.tif
#> See summary() for an overview, and read_ihydro() to read a layer.
```

`hydro_out$outfile` is the path of the GeoPackage. With
`return_products = TRUE`, the rasters are also in the returned object
(“Also held in this object” above):

- `dem_final.tif`: the DEM after stream burning and depression
  correction.
- `dem_d8.tif`: D8 flow direction.
- `dem_accum_d8.tif`: D8 flow accumulation (cells).
- `dem_accum_d8_sca.tif`: D8 flow accumulation (specific catchment
  area).
- `dem_streams_d8.tif`: streams extracted at `threshold`.

Whatever `return_products` is, every layer can be read from the
GeoPackage with
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md).

The effect of stream burning is the difference between the conditioned
and the original DEM: the cells on the mapped streams are lowered where
the DEM does not already fall along them. The settings that were used,
and how much was carved, are in the table `flowdir_settings`. The table
`ihydro_versions` has the versions of ihydro and WhiteboxTools that ran
each step:

``` r

read_ihydro(hydro_out, "flowdir_settings")
#> # A tibble: 9 × 2
#>   setting             value            
#>   <chr>               <chr>            
#> 1 burn_streams        <SpatVector>     
#> 2 burn_method         carve            
#> 3 depression_corr     breach           
#> 4 burn_carved_share   0.751066560299677
#> 5 burn_carved_mean    1.57290891212463 
#> 6 burn_carved_max     18.2183413394523 
#> 7 threshold           100              
#> 8 min_length          10               
#> 9 network_fingerprint cmdgigjffonp

read_ihydro(hydro_out, "ihydro_versions")
#> # A tibble: 1 × 3
#>   step            ihydro whitebox_tools
#>   <chr>           <chr>  <chr>         
#> 1 process_flowdir 0.2.3  2.4.0
```

``` r

burn_effect <- read_ihydro(hydro_out, "dem_final") - toy_dem

tm_shape(burn_effect) +
  tm_raster(
    col.scale = tm_scale_continuous(values = "-brewer.blues", limits = c(-5, 0), outliers.trunc = c(TRUE, TRUE)),
    col.legend = tm_legend(title = "Change in\nelevation (m)")
  ) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-6-1.png)

[`plot()`](https://rspatial.github.io/terra/reference/plot.html) maps
what an `ihydro` object holds so far. After this step, that is the
stream cells extracted at `threshold`, here over the flow accumulation
(log10 of the number of upstream cells):

``` r

plot(hydro_out, background = "dem_accum_d8")
```

![](hydrology_files/figure-html/unnamed-chunk-7-1.png)

An `ihydro` object can be made from any existing GeoPackage, e.g. one
made in an earlier R session:

``` r

hydro_out_new <- as_ihydro(output_filename_hydro)
ihydro_layers(hydro_out_new)
#>            layer_name data_type data_group
#> 1             dem_raw    Raster      hydro
#> 2           dem_final    Raster      hydro
#> 3              dem_d8    Raster      hydro
#> 4        dem_accum_d8    Raster      hydro
#> 5    dem_accum_d8_sca    Raster      hydro
#> 6      dem_streams_d8    Raster      hydro
#> 7  dem_streams_d8_sub    Raster      hydro
#> 8    flowdir_settings     Table       meta
#> 9     ihydro_versions     Table       meta
#> 10         DEM_Extent    Vector       meta
```

## 2. Stream vectors and subbasins: `generate_vectors()`

[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
produces subcatchment polygons (subbasins), stream lines, stream links
(the downstream-most point of each subbasin) and stream points (the
stream lines as individual points), all attributed.

Responses are usually measured at discrete sampling locations. To keep
their position on the network (e.g. upstream vs downstream of an
effluent outflow),
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
snaps the sampling points to the nearest stream and splits the stream
lines and subbasins at them.

``` r

hydro_out <- generate_vectors(
  input = hydro_out,
  points = file.path(ex_loc, "sites.shp"), # optional sampling locations
  site_id_col = "site_id", # column of unique site IDs, carried into all products
  snap_distance = 250L, # points further than 250 m from a stream are dropped
  break_on_noSnap = FALSE, # by default an unsnapped point is an error
  return_products = TRUE,
  temp_dir = NULL,
  verbose = TRUE
)

ihydro_layers(hydro_out)
#>            layer_name data_type    data_group
#> 1             dem_raw    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8   stream_links_attr     Table         hydro
#> 9  stream_points_attr     Table         hydro
#> 10   flowdir_settings     Table          meta
#> 11    ihydro_versions     Table          meta
#> 12        site_id_col     Table          meta
#> 13     Subbasins_poly    Vector         hydro
#> 14       stream_lines    Vector         hydro
#> 15       stream_links    Vector         hydro
#> 16      stream_points    Vector         hydro
#> 17         DEM_Extent    Vector          meta
#> 18    original_points    Vector sample_points
#> 19     snapped_points    Vector sample_points
```

A few columns are used throughout the vector layers:

- `link_id`: identifies reaches (links: the stream length between two
  confluences).
- `trib_id`: identifies tributaries. At a confluence, the shorter
  channel gets a new `trib_id` and the longer one keeps its ID.
- `uslink_id*`/`dslink_id*` and `ustrib_id*`/`dstrib_id*`: the upstream
  and downstream links and tributaries.

Sampling points split their link. The inserted links get `link_id`
values that increase with decimal places from downstream to upstream:
`10` stays the pour point of the original link, and `10.1`, `10.2`, …
are sampling points going upstream.

New layers (in the returned object when `return_products = TRUE`):

- `subbasins`: subbasin polygons, with `link_id` and the reach
  contributing area (m²).
- `stream_lines`: stream lines, with `link_id`.
- `stream_lines_virtual`: only for networks with virtual streams (see
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)):
  the lines along their virtual streams (see
  [`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md)).
- `points`: points along the lines, identifying nodes (confluences) and
  links, with `link_id`, `trib_id`, upstream and downstream IDs and
  other attributes.
- `links`: pour points of the subbasins, with `link_id` and other
  attributes.
- `snapped_points`: the sampling points snapped to the network. Points
  beyond `snap_distance` are removed (with a warning if
  `break_on_noSnap = FALSE`).

[`plot()`](https://rspatial.github.io/terra/reference/plot.html) now
draws the vector layers: the subbasins, the stream lines and the snapped
sampling points, over the conditioned DEM.
[`summary()`](https://rspatial.github.io/terra/reference/summary.html)
gives the size of the network and the steps of the workflow that have
been run:

``` r

plot(hydro_out)
```

![](hydrology_files/figure-html/unnamed-chunk-10-1.png)

``` r

summary(hydro_out)
#> <ihydro> /tmp/RtmpTH2Ae6/ihydro_hydrology/Processed_Hydrology.gpkg (7.4 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins
#> Stream network
#>   Links              1,303
#>   Outlets            51
#>   Stream cells       13,054
#>   Stream length      458.1 km
#>   Subbasin area      199.39 km2
#>   Sampling points    60 (site_id)
```

The stream links carry the attributes computed by WhiteboxTools, such as
stream orders and upstream channel length. Here the lines are coloured
by Strahler order:

``` r

attrs <- read_ihydro(hydro_out, "stream_links_attr")

hydro_out$stream_lines |>
  mutate(link_id = as.character(link_id)) |>
  left_join(attrs |> select(link_id, StOrd_Str), by = "link_id") |>
  mutate(StOrd_Str = factor(StOrd_Str)) |>
  tm_shape() +
  tm_lines(
    col = "StOrd_Str",
    col.scale = tm_scale_categorical(values = colorRampPalette(c("#9ecae1", "#08306b"))(6)),
    col.legend = tm_legend(title = "Strahler order"),
    lwd = "StOrd_Str",
    lwd.scale = tm_scale_categorical(values = seq(0.5, 3, length.out = 6)),
    lwd.legend = tm_legend_combine("col")
  ) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-12-1.png)

The original sampling points (black) and where they were snapped onto
the network (grey), over the conditioned DEM:

``` r

tm_shape(hydro_out$dem_final.tif) +
  tm_raster(
    col.scale = tm_scale(values = "cividis"),
    col.legend = tm_legend_hide()
  ) +
  tm_shape(hydro_out$stream_lines) +
  tm_lines(col = "red", col_alpha = 0.5, lwd = 2) +
  tm_shape(hydro_out$snapped_points) +
  tm_dots(fill = "darkgray", size = 0.35, col = "black", lwd = 1) +
  tm_shape(read_sf(file.path(ex_loc, "sites.shp"))) +
  tm_dots(fill = "black", size = 0.35, col = "black", lwd = 1) +
  tm_layout(frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-13-1.png)

Up close, each site is moved onto the nearest stream line, and the link
it falls on is split there. Site 34 (white: as given; black: snapped)
lies about half way along its link, which becomes two links of nearly
the same length:

``` r

site_zoom <- hydro_out$snapped_points |> filter(site_id == "34")
zoom_box <- st_bbox(st_buffer(site_zoom, 700))
orig <- read_sf(file.path(ex_loc, "sites.shp"))
snap_lines <- st_sfc(
  mapply(
    function(a, b) st_linestring(rbind(st_coordinates(a), st_coordinates(b))),
    st_geometry(orig[match(hydro_out$snapped_points$site_id, orig$site_id), ]),
    st_geometry(hydro_out$snapped_points),
    SIMPLIFY = FALSE
  ),
  crs = st_crs(orig)
)

split_links <- hydro_out$stream_lines |>
  mutate(base_link = floor(as.numeric(link_id)), link_id = as.character(link_id)) |>
  filter(base_link == floor(as.numeric(site_zoom$link_id)))

tm_shape(hydro_out$stream_lines, bbox = zoom_box) +
  tm_lines(col = "grey60", lwd = 2) +
  tm_shape(split_links) +
  tm_lines(
    col = "link_id",
    col.scale = tm_scale_categorical(values = c("#257de0", "#f47230", "#00b894")),
    col.legend = tm_legend(title = "link_id"),
    lwd = 4
  ) +
  tm_shape(st_sf(geometry = snap_lines)) +
  tm_lines(col = "black", lty = "dashed") +
  tm_shape(orig) +
  tm_symbols(shape = 21, fill = "white", col = "black", lwd = 1.5, size = 0.6) +
  tm_shape(hydro_out$snapped_points) +
  tm_dots(fill = "black", size = 0.6) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-14-1.png)

## 3. Flow path lookups: `trace_flowpaths()`

To retrieve catchments and flow paths quickly,
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
builds lookup tables of every link upstream (`us_flowpaths`) and
downstream (`ds_flowpaths`) of each link. With `pwise_dist = TRUE` it
also computes pairwise distances (see
[`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md)).

``` r

hydro_out <- trace_flowpaths(
  input = hydro_out,
  pwise_dist = TRUE, # all flow-connected pairwise distances
  pwise_all_links = FALSE, # flow-unconnected distances too (can be slow)
  temp_dir = NULL,
  return_products = TRUE,
  verbose = TRUE
)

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

head(hydro_out$us_flowpaths)
#> # A tibble: 6 × 2
#>   pour_point_id origin_link_id
#>   <chr>         <chr>         
#> 1 1             1             
#> 2 10            10            
#> 3 100           100           
#> 4 1000          134           
#> 5 1000          1139          
#> 6 1000          1150

head(hydro_out$ds_flowpaths |> arrange(destination_link_id))
#> # A tibble: 6 × 2
#>   destination_link_id origin_link_id
#>   <chr>               <chr>         
#> 1 1                   1             
#> 2 10                  10            
#> 3 100                 100           
#> 4 1000                134           
#> 5 1000                1139          
#> 6 1000                1150
```

For example, the links upstream of link `800`, and the links downstream
of the link that sampling site `62` sits on:

``` r

us_800 <- hydro_out$us_flowpaths |>
  filter(pour_point_id == "800")

site_62_link <- hydro_out$snapped_points$link_id[hydro_out$snapped_points$site_id == "62"]

ds_62 <- hydro_out$ds_flowpaths |>
  filter(origin_link_id == site_62_link)

lines_out <- hydro_out$stream_lines |>
  filter(link_id %in% us_800$origin_link_id | link_id %in% ds_62$destination_link_id)
sub_out <- hydro_out$subbasins |>
  filter(link_id %in% us_800$origin_link_id | link_id %in% ds_62$destination_link_id)

tm_shape(hydro_out$stream_lines) +
  tm_lines(col = "grey80") +
  tm_shape(sub_out) +
  tm_polygons(fill = "white", fill_alpha = 0.2) +
  tm_shape(lines_out) +
  tm_lines(col = "blue", col_alpha = 0.5, lwd = 3) +
  tm_shape(hydro_out$links |> filter(link_id %in% c("800", site_62_link))) +
  tm_dots(size = 0.45, col = "black", lwd = 1) +
  tm_layout(frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-16-1.png)

## 4. Catchments: `get_catchment()`

With the lookups in place, the catchment of any link or sampling point
is the union of its upstream subbasins:

``` r

subbasin_catchments <- get_catchment(
  input = hydro_out,
  sample_points = NULL,
  link_id = "838" # an arbitrary reach
)

point_catchments <- get_catchment(
  input = hydro_out,
  sample_points = c("1", "25"), # sampling sites
  link_id = NULL
)

tm_shape(bind_rows(subbasin_catchments, point_catchments)) +
  tm_polygons(col = "black", fill_alpha = 0.2, lwd = 4) +
  tm_shape(hydro_out$stream_lines) +
  tm_lines(col = "blue", col_alpha = 0.5, lwd = 2) +
  tm_layout(frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-17-1.png)

## The whole workflow in one step: `process_hydrology()`

[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
runs
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
and
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
in one call. Here with a higher stream initiation threshold, which gives
a sparser network and runs faster:

``` r

output_filename_hydro_sparse <- file.path(ex_loc, "Processed_Hydrology_sparse.gpkg")

hydro_out_sparse <- process_hydrology(
  dem = toy_dem,
  output_filename = output_filename_hydro_sparse,
  depression_corr = "breach",
  threshold = 500L,
  points = hydro_out$snapped_points,
  site_id_col = "site_id",
  break_on_noSnap = FALSE,
  pwise_dist = TRUE,
  pwise_all_links = FALSE,
  return_products = FALSE,
  temp_dir = NULL,
  verbose = FALSE
)

summary(hydro_out_sparse)
#> <ihydro> /tmp/RtmpTH2Ae6/ihydro_hydrology/Processed_Hydrology_sparse.gpkg (5.3 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins, flow paths, pairwise distances
#> Stream network
#>   Links              286
#>   Outlets            20
#>   Stream cells       5,798
#>   Stream length      206.8 km
#>   Subbasin area      192.52 km2
#>   Sampling points    60 (site_id)
```

The stream initiation `threshold` sets how far up the valleys the
network reaches. The two networks built in this article, side by side:

``` r

net_dense <- tm_shape(hydro_out$stream_lines) +
  tm_lines(col = "#1f5f8b") +
  tm_title(paste0("threshold = 100 cells (", nrow(hydro_out$stream_lines), " links)")) +
  tm_layout(frame = FALSE)

sparse_lines <- read_ihydro(hydro_out_sparse, "stream_lines")
net_sparse <- tm_shape(sparse_lines) +
  tm_lines(col = "#1f5f8b") +
  tm_shape(read_ihydro(hydro_out_sparse, "stream_links")) +
  tm_dots(size = 0.05, fill = "black") +
  tm_title(paste0("threshold = 500 cells (", nrow(sparse_lines), " links)")) +
  tm_layout(frame = FALSE)

tmap_arrange(net_dense, net_sparse, ncol = 2)
```

![](hydrology_files/figure-html/unnamed-chunk-19-1.png)

## Stream burning options

A DEM does not always put the streams where they are mapped, least of
all in flat ground or at a coarse resolution. Burning the mapped streams
into the DEM makes the derived network follow them. This section
compares the options on the example data: no burn, carving, the sloped
burn and the trench burn.

### Check the mapped streams first

The burns only use *where* the mapped streams are, so they do not need
clean lines. It is still worth knowing what a layer contains, and
`stream_heads = "burn_streams"` uses the ends of the lines.
[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
reports the usual problems of a mapped stream layer:

``` r

checked <- check_streams(mapped_streams, dem = toy_dem)

checked$summary |> knitr::kable()
```

| check | n | detail |
|:---|---:|:---|
| lines | 8288 | single lines checked |
| multipart | 0 | features with more than one part |
| dropped | 0 | empty or zero-length lines dropped |
| gaps | 329 | ends within the tolerance of another line, not touching it |
| missing_nodes | 21 | ends on another line, between its ends |
| crossings | 3 | places where two lines cross and neither ends |
| duplicates | 0 | lines with the geometry of an earlier line |
| loops | 46 | closed loops (294 lines in loops) |
| parts | 108 | connected parts, as the lines are |
| parts_snapped | 54 | connected parts, with gaps and missing nodes joined |
| reversed | 110 | lines digitized against the others |
| direction | NA | lines are digitized downstream |

- An end that nearly touches another line is a **gap**, and an end that
  lies on a line that is not split there is a **missing node**. Neither
  is a stream head.
- The lines of a **loop** (a braided channel, or two channels around an
  island) cannot both be followed: a D8 flow direction leaves each cell
  in one direction only.
- Lines **digitized against the others** do not matter to the burns,
  which never read the direction of a line.

`checked$issues` has the places of the gaps, missing nodes and
crossings, and `checked$ends` the ends that touch no other line, where
streams are traced from.

### Four ways to condition the DEM

To compare the burns and nothing else, the streams of all four networks
are traced from the same stream heads: the free ends of the mapped
streams (`stream_heads = "burn_streams"`).

``` r

burn_flowdir <- function(name, ...) {
  process_flowdir(
    dem = toy_dem,
    burn_streams = mapped_streams,
    stream_heads = "burn_streams",
    depression_corr = "breach",
    output_filename = file.path(ex_loc, paste0("burn_", name, ".gpkg")),
    ...
  )
}

burns <- list(
  # the DEM as it is: only its depressions are removed
  "No burn" = burn_flowdir("none", burn_method = "none"),
  # the default: nothing to set
  "Carving" = burn_flowdir("carve"),
  # width and depth are estimated
  "Sloped burn" = burn_flowdir("slope", burn_method = "slope"),
  # a trench of a chosen depth
  "Trench burn" = burn_flowdir("trench", burn_depth = 5)
)
```

Carving was given no settings. The table `flowdir_settings` records what
it did:

``` r

read_ihydro(burns[["Carving"]], "flowdir_settings")
#> # A tibble: 9 × 2
#>   setting             value            
#>   <chr>               <chr>            
#> 1 burn_streams        <SpatVector>     
#> 2 burn_method         carve            
#> 3 depression_corr     breach           
#> 4 burn_carved_share   0.751066560299677
#> 5 burn_carved_mean    1.57290891212463 
#> 6 burn_carved_max     18.2183413394523 
#> 7 stream_heads        1603             
#> 8 virtual_dist        60               
#> 9 network_fingerprint akbongfjkgob
```

- `burn_carved_share` is the share of the cells on the mapped streams
  that were lowered, and `burn_carved_mean` and `burn_carved_max` their
  mean and largest lowering. A cell is lowered to just below the ground
  next to it and the stream cells upstream of it, and left alone where
  it already is.
- A large `burn_carved_max` is a place where a mapped stream crosses
  high ground in the DEM: a road embankment over a culvert, or a line
  that is wrong.
- `depression_corr` is `"breach"` after carving or a sloped burn unless
  you choose otherwise.

The sloped burn was given no width or depth, and estimated them:

``` r

read_ihydro(burns[["Sloped burn"]], "flowdir_settings")
#> # A tibble: 12 × 2
#>    setting             value            
#>    <chr>               <chr>            
#>  1 burn_streams        <SpatVector>     
#>  2 burn_method         slope            
#>  3 depression_corr     breach           
#>  4 burn_slope_dist     90               
#>  5 burn_slope_depth    2.15756378173828 
#>  6 burn_slope_shape    2                
#>  7 burn_carved_share   0.445527383718914
#>  8 burn_carved_mean    1.41699468600802 
#>  9 burn_carved_max     18.2183187057076 
#> 10 stream_heads        1603             
#> 11 virtual_dist        60               
#> 12 network_fingerprint nblccmbgidmo
```

- `burn_slope_dist` is three cells, the narrowest slope that reaches
  beyond the cells beside a stream.
- `burn_slope_depth` comes from the terrain across the mapped streams:
  for each cell on a mapped stream, how far it lies above the lowest
  ground beside it. The depth is the one that leaves nine tenths of
  those cells lower than the ground beside them.

### What each burn does to the DEM

The change of the DEM (conditioned less original), in a small part of
the area. Carving changes only the cells on the mapped streams. The
sloped burn also lowers a band of ground towards each of them. The
trench burn cuts a channel of one depth, and smooths the whole DEM:

``` r

zoom <- ext(toy_dem) * 0.2
burn_change <- rast(lapply(
  c("Carving", "Sloped burn", "Trench burn"),
  function(name) crop(read_ihydro(burns[[name]], "dem_final") - toy_dem, zoom)
))
names(burn_change) <- c("Carving", "Sloped burn", "Trench burn")

tm_shape(burn_change) +
  tm_raster(
    col.scale = tm_scale_continuous(values = "-brewer.blues", limits = c(-6, 0), outliers.trunc = c(TRUE, TRUE)),
    col.legend = tm_legend(
      title = "Change in elevation (m)",
      orientation = "landscape",
      position = tm_pos_out("center", "bottom")
    ),
    col.free = FALSE
  ) +
  tm_facets(ncol = 3) +
  tm_layout(frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-24-1.png)

### How well the streams follow the mapped ones

[`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
compares a derived network with the mapped streams: the share of each
that lies within a tolerance of the other, and how much the DEM was
changed to get there. Here with a tolerance of one cell:

``` r

assessed <- lapply(burns, assess_streams, streams = mapped_streams, tolerance = 30)

bind_rows(lapply(assessed, function(a) a$summary), .id = "burn") |>
  transmute(
    Burn = burn,
    `Mapped streams matched (%)` = round(100 * mapped_matched),
    `Derived streams matched (%)` = round(100 * stream_matched),
    `Median offset (m)` = round(offset_median),
    `DEM cells changed (%)` = round(100 * dem_changed),
    `Mean change (m)` = round(dem_mean_change, 2),
    `Largest lowering (m)` = round(dem_max_lowered, 1)
  ) |>
  knitr::kable()
```

| Burn | Mapped streams matched (%) | Derived streams matched (%) | Median offset (m) | DEM cells changed (%) | Mean change (m) | Largest lowering (m) |
|:---|---:|---:|---:|---:|---:|---:|
| No burn | 78 | 83 | 16 | 4 | 0.02 | 12.0 |
| Carving | 94 | 99 | 13 | 11 | 0.16 | 18.7 |
| Sloped burn | 94 | 99 | 13 | 53 | 0.58 | 20.8 |
| Trench burn | 91 | 98 | 15 | 66 | 1.10 | 18.4 |

- **Mapped streams matched** is the share of the mapped stream length
  with a derived stream within the tolerance; the rest is mapped stream
  that the network misses.
- **Derived streams matched** is the share of the derived stream length
  that runs along a mapped stream; the rest is where a traced flow path
  leaves the mapped streams.
- The **change of the DEM** includes the depression correction, which is
  why it is not zero without a burn.

All three burns bring the network much closer to the mapped streams than
the DEM alone. They differ less in how well the streams match than in
what they do to the DEM to get there: carving changes it least, and has
nothing to be chosen. A closer match is not always a better network:
these numbers measure agreement with the mapped streams, and a mapped
stream can be wrong.

The stretches that do not match are returned as lines. The mapped
streams that the network misses (red), without a burn and with carving,
in the middle of the area:

``` r

middle <- ext(toy_dem) * 0.4
middle <- st_bbox(
  c(xmin = xmin(middle), xmax = xmax(middle), ymin = ymin(middle), ymax = ymax(middle)),
  crs = st_crs(crs(toy_dem))
)

missed <- function(name) {
  tm_shape(mapped_streams, bbox = middle) +
    tm_lines(col = "grey70") +
    tm_shape(assessed[[name]]$mapped_unmatched) +
    tm_lines(col = "#d7301f", lwd = 2) +
    tm_title(name) +
    tm_layout(frame = FALSE)
}

tmap_arrange(missed("No burn"), missed("Carving"), ncol = 2)
```

![](hydrology_files/figure-html/unnamed-chunk-26-1.png)

### Choosing

| Situation | Suggested settings |
|----|----|
| Mapped streams available, any DEM | `burn_streams` alone: carving |
| The network should have the extent of the mapped streams | add `stream_heads = "burn_streams"`; `threshold` is not needed |
| Streams from `threshold`, but only where they follow the mapped streams | add `stream_keep_thresh`, see [`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md) |
| The ground beside the mapped streams should drain to them as well | `burn_method = "slope"`; a wider `burn_slope_dist` reaches farther, and the depth is estimated for it |
| A trench of a known depth along the mapped streams | `burn_depth` (the trench burn), with `burn_slope_dist` and `burn_slope_depth` for a slope around it |
| Mapped streams only for the stream heads, on a DEM that is trusted | `burn_method = "none"` |

Carving follows the mapped streams wherever they lead: a stream mapped
across a rise is cut through it. That is what a culvert under a road
needs, and what a wrong line gets too.
[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
before, and `burn_carved_max` and
[`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
after, show where to look.

In a network traced from stream heads, the stream cells farther than
`virtual_dist` (two cells by default) from every mapped stream are
*virtual* streams:
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
flags them, and sampling points are not snapped to them.
