# Load an example data layer

Loads one of the example layers that come with the package: a DEM,
mapped streams, sampling sites and landscape layers of a small area in
North Carolina, USA.

## Usage

``` r
ex_data(
  layer = c("elev_ned_30m.tif", "geology.shp", "lakes.shp", "landuse_r.tif",
    "pointsources.shp", "sites_nc.shp", "streams.shp")
)
```

## Arguments

- layer:

  Character. The layer to load; one of the file names listed in Details.
  Default `"elev_ned_30m.tif"`.

## Value

A `SpatRaster` for the `.tif` layers, and a `SpatVector` for the `.shp`
layers.

## Details

The layers are those of the 'openSTARS' package
(<https://github.com/MiKatt/openSTARS>), and are read from a zip archive
in the package:

- `"elev_ned_30m.tif"`: elevation (DEM), 30 m cells;

- `"streams.shp"`: mapped streams;

- `"sites_nc.shp"`: sampling sites, with `site_id` and a response
  `value`;

- `"landuse_r.tif"`: land use classes (raster);

- `"geology.shp"`: geology polygons;

- `"lakes.shp"`: lake polygons;

- `"pointsources.shp"`: point sources.

## See also

[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md),
whose examples use these layers.

## Examples

``` r
if (FALSE) { # \dontrun{
dem <- ex_data("elev_ned_30m.tif")
streams <- ex_data("streams.shp")

terra::plot(dem)
terra::plot(streams, col = "blue", add = TRUE)
} # }
```
