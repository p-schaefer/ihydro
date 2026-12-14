# Read a layer of an ihydro GeoPackage

Reads one raster, vector layer or table from the GeoPackage of an
`ihydro` object.

## Usage

``` r
read_ihydro(ihydro, layer, collect = TRUE)
```

## Arguments

- ihydro:

  An `ihydro` object.

- layer:

  Character. The name of the layer to read; one of the `layer_name`s
  listed by
  [`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md).

- collect:

  Logical. Only used for tables: if `TRUE` (default), the table is read
  into memory. If `FALSE`, a lazy `dplyr` query on the database is
  returned, which keeps the stored column types.

## Value

The layer:

- a `SpatRaster` for rasters;

- an `sf` object for vector layers;

- a tibble for tables.

## Details

`link_id` is returned as text (character) from every layer and table,
whatever type it is stored with: link IDs are numbers in the rasters and
some layers, and links split at sampling points have decimals
(`"10.1"`), so text is the form that can be matched across layers.

## See also

[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md)
for the layers of an `ihydro` object.

## Examples

``` r
# \dontrun{
hydro <- as.ihydro("path/to/hydro.gpkg")
#> Error in as.ihydro("path/to/hydro.gpkg"): `file` does not exist: path/to/hydro.gpkg

ihydro_layers(hydro)
#> Error: object 'hydro' not found

stream_lines <- read_ihydro(hydro, "stream_lines")
#> Error: object 'hydro' not found
flow_accumulation <- read_ihydro(hydro, "dem_accum_d8")
#> Error: object 'hydro' not found
link_attributes <- read_ihydro(hydro, "stream_links_attr")
#> Error: object 'hydro' not found
# }
```
