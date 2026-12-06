# Print, summarise and plot an ihydro object

An `ihydro` object stands for a GeoPackage. These methods show what is
in it:

- [`print()`](https://rdrr.io/r/base/print.html) lists the layers of the
  GeoPackage, by group;

- [`summary()`](https://rdrr.io/r/base/summary.html) reads the size of
  the DEM and of the stream network, and which steps of the workflow
  have been run;

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws a map
  of the stream network.

## Usage

``` r
# S3 method for class 'ihydro'
print(x, ...)

# S3 method for class 'ihydro'
summary(object, ...)

# S3 method for class 'summary.ihydro'
print(x, ...)

# S3 method for class 'ihydro'
plot(x, background = c("dem_final", "dem_accum_d8", "none"), ...)
```

## Arguments

- x, object:

  An `ihydro` object.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), passed
  to
  [`terra::plot()`](https://rspatial.github.io/terra/reference/plot.html)
  for the background raster (e.g. `main` for a title, `col`, or
  `plg = list(title = "Elevation (m)")` for the title of the colour
  scale). Not used by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

- background:

  Character. The raster drawn under the network: `"dem_final"` (default;
  the conditioned DEM), `"dem_accum_d8"` (the flow accumulation, on a
  log scale), or `"none"`.

## Value

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `x`,
  invisibly.

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.ihydro`, a list with the elements `file`, `file_size`
  (bytes), `layers` (as from
  [`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md)),
  `dem` (`ncol`, `nrow`, `resolution`, `crs`, `in_meters`), `network`
  (`links`, `stream_cells`, `stream_length`, `virtual_length`,
  `outlets`, `subbasin_area`, `site_id_col`, `sites`), `steps` (a named
  logical vector of the steps that have been run), `catchments` (the
  number of cached catchments), `loi` (the numbers of `numeric` and
  `categorical` layers of interest) and `weights` (the weighting schemes
  with layers). Parts the GeoPackage does not have are `NULL`. It has a
  [`print()`](https://rdrr.io/r/base/print.html) method.

## Details

[`summary()`](https://rdrr.io/r/base/summary.html) counts rows in the
GeoPackage and reads the header of one raster; no layer is read into
memory. The lengths and areas it returns are in the units of the CRS of
the DEM (normally meters and square meters); printed, they are in
kilometers when the CRS is in meters.

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws what the
GeoPackage holds, from the bottom up: the `background` raster, the
subbasins, the stream lines (the stream cells of `dem_streams_d8_sub`
when the lines have not been made yet), the virtual streams of a trimmed
network, and the sampling points. For a GeoPackage without a stream
network (layers of interest, weights), its first raster layers are
plotted.

## See also

[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md)
for the layers as a data frame, and
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md)
to read one.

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
  break_on_noSnap = FALSE # and is dropped with a warning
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

# print(): the layers of the GeoPackage, by group
hydro
#> <ihydro> /tmp/RtmpX5mgvm/file245a4c72377c.gpkg
#>   hydro (13):        dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (7 more)
#>   sample_points (2): original_points, snapped_points
#>   flow_path (2):     ds_flowpaths, us_flowpaths
#>   meta (3):          site_id_col, unnest_catchment, DEM_Extent
#> See summary() for an overview, and read_ihydro() to read a layer.

# summary(): the size of the network, and the steps that have been run
summary(hydro)
#> <ihydro> /tmp/RtmpX5mgvm/file245a4c72377c.gpkg (5.0 MB)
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

# the numbers behind it, in the units of the CRS
network <- summary(hydro)$network
network$links
#> [1] 273
network$stream_length / 1000 # km
#> [1] 197.4545

# plot(): a map of the network over the DEM ...
plot(hydro)


# ... or over the flow accumulation (log10 of the upstream cells)
plot(hydro, background = "dem_accum_d8")


# Layers of interest have no stream network: plot() draws the rasters
landcover <- ex_data("landuse_r.tif")
names(landcover) <- "LC"
loi <- process_loi(
  dem = ex_data("elev_ned_30m.tif"),
  cat_inputs = list(landcover = landcover),
  output_filename = tempfile(fileext = ".gpkg")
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
summary(loi)
#> <ihydro> /tmp/RtmpX5mgvm/file245a1cc01eee.gpkg (0.4 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Layers of interest
#>   Numeric            0
#>   Categorical        7
plot(loi)
```
