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
DEM-derived streams follow it. **ihydro** implements a simplified stream
burning method: the DEM is lowered by `burn_depth` along the mapped
streams, and a gentler slope of `burn_slope_depth` over
`burn_slope_dist` meters guides flow towards them. See
[here](https://proceedings.esri.com/library/userconf/proc99/proceed/papers/pap802/p802.htm#Trois)
for more detailed approaches. (To go further and keep *only* the DEM
streams that follow the mapped ones, see
[`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md).)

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
  burn_depth = 5,
  burn_slope_dist = 500,
  burn_slope_depth = 5,
  min_length = 10,
  depression_corr = "breach",
  threshold = 100L,
  return_products = TRUE,
  output_filename = output_filename_hydro,
  temp_dir = NULL,
  verbose = TRUE
)

# Printing the object lists the layers in the GeoPackage
hydro_out
#> <ihydro> /tmp/RtmpoTe2cp/ihydro_hydrology/Processed_Hydrology.gpkg
#>   hydro (7): dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (1 more)
#>   meta (1):  DEM_Extent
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
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md).

The effect of stream burning is the difference between the conditioned
and the original DEM: the mapped streams are cut in by `burn_depth`,
inside a shallow valley of width `burn_slope_dist`.

``` r

burn_effect <- read_ihydro(hydro_out, "dem_final") - toy_dem

tm_shape(burn_effect) +
  tm_raster(
    col.scale = tm_scale_continuous(values = "-brewer.blues", limits = c(-10, 0), outliers.trunc = c(TRUE, TRUE)),
    col.legend = tm_legend(title = "Change in\nelevation (m)")
  ) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-5-1.png)

[`plot()`](https://rspatial.github.io/terra/reference/plot.html) maps
what an `ihydro` object holds so far. After this step, that is the
stream cells extracted at `threshold`, here over the flow accumulation
(log10 of the number of upstream cells):

``` r

plot(hydro_out, background = "dem_accum_d8")
```

![](hydrology_files/figure-html/unnamed-chunk-6-1.png)

An `ihydro` object can be made from any existing GeoPackage, e.g. one
made in an earlier R session:

``` r

hydro_out_new <- as_ihydro(output_filename_hydro)
ihydro_layers(hydro_out_new)
#>           layer_name data_type data_group
#> 1            dem_raw    Raster      hydro
#> 2          dem_final    Raster      hydro
#> 3             dem_d8    Raster      hydro
#> 4       dem_accum_d8    Raster      hydro
#> 5   dem_accum_d8_sca    Raster      hydro
#> 6     dem_streams_d8    Raster      hydro
#> 7 dem_streams_d8_sub    Raster      hydro
#> 8         DEM_Extent    Vector       meta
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
#> 10        site_id_col     Table          meta
#> 11     Subbasins_poly    Vector         hydro
#> 12       stream_lines    Vector         hydro
#> 13       stream_links    Vector         hydro
#> 14      stream_points    Vector         hydro
#> 15         DEM_Extent    Vector          meta
#> 16    original_points    Vector sample_points
#> 17     snapped_points    Vector sample_points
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
- `stream_lines_virtual`: only for networks trimmed with
  `stream_keep_thresh`: the lines along their virtual streams (see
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

![](hydrology_files/figure-html/unnamed-chunk-9-1.png)

``` r

summary(hydro_out)
#> <ihydro> /tmp/RtmpoTe2cp/ihydro_hydrology/Processed_Hydrology.gpkg (7.3 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins
#> Stream network
#>   Links              1,247
#>   Outlets            50
#>   Stream cells       12,805
#>   Stream length      450.3 km
#>   Subbasin area      199.79 km2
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

![](hydrology_files/figure-html/unnamed-chunk-11-1.png)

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

![](hydrology_files/figure-html/unnamed-chunk-12-1.png)

Up close, each site is moved onto the nearest stream line, and the link
it falls on is split there:

``` r

site_zoom <- hydro_out$snapped_points |> filter(site_id == "62")
zoom_box <- st_bbox(st_buffer(site_zoom, 600))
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
  tm_dots(fill = "white", col = "black", size = 0.6) +
  tm_shape(hydro_out$snapped_points) +
  tm_dots(fill = "black", size = 0.6) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](hydrology_files/figure-html/unnamed-chunk-13-1.png)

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
#> 4 1000          130           
#> 5 1000          1089          
#> 6 1000          1088.1

head(hydro_out$ds_flowpaths |> arrange(destination_link_id))
#> # A tibble: 6 × 2
#>   destination_link_id origin_link_id
#>   <chr>               <chr>         
#> 1 1                   1             
#> 2 10                  10            
#> 3 100                 100           
#> 4 1000                130           
#> 5 1000                1089          
#> 6 1000                1088.1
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

![](hydrology_files/figure-html/unnamed-chunk-15-1.png)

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

![](hydrology_files/figure-html/unnamed-chunk-16-1.png)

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
  burn_depth = 5,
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
#> <ihydro> /tmp/RtmpoTe2cp/ihydro_hydrology/Processed_Hydrology_sparse.gpkg (5.3 MB)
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

![](hydrology_files/figure-html/unnamed-chunk-18-1.png)
