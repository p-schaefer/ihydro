# Open an ihydro GeoPackage, list its layers and read them

The functions of the package write their results to a GeoPackage, and an
`ihydro` object stands for that file.

- `as.ihydro()` (or `as_ihydro()`) opens an existing GeoPackage as an
  `ihydro` object, to continue with one made in an earlier session.

- `ihydro_layers()` lists every raster, vector layer and table in it,
  with the group it belongs to: what has been computed so far, and the
  layer names to give to `read_ihydro()`.

- `read_ihydro()` reads one raster, vector layer or table.

## Usage

``` r
as.ihydro(file)

as_ihydro(file)

ihydro_layers(input)

read_ihydro(ihydro, layer, collect = TRUE)
```

## Arguments

- file:

  Character. Path of an existing GeoPackage (`.gpkg`).

- input, ihydro:

  An `ihydro` object.

- layer:

  Character. The name of the layer to read; one of the `layer_name`s
  listed by `ihydro_layers()`.

- collect:

  Logical. Only used for tables: if `TRUE` (default), the table is read
  into memory. If `FALSE`, a lazy `dplyr` query on the database is
  returned, which keeps the stored column types.

## Value

- `as.ihydro()`, `as_ihydro()`: an `ihydro` object, a list with the
  element `outfile`, the normalised path of the GeoPackage.

- `ihydro_layers()`: a data frame with one row per layer: `layer_name`,
  the name of the layer in the GeoPackage; `data_type`, `"Raster"`,
  `"Vector"` or `"Table"`; and `data_group`, its group (see Groups of
  layers).

- `read_ihydro()`: the layer, a `SpatRaster` for a raster, an `sf`
  object for a vector layer, and a tibble for a table.

## Details

An `ihydro` object does not hold the data: it is a list whose element
`outfile` is the path of the GeoPackage, and the layers are read from
the file when they are needed. `as_ihydro()` is the same function as
`as.ihydro()` under a snake case name.

## Groups of layers

The groups (`data_group`) that `ihydro_layers()` gives:

- `hydro`: the DEM-derived rasters (`dem_*`) and the stream network
  (`stream_lines`, `stream_links`, `stream_points`, `Subbasins_poly`,
  `Catchment_poly` and the attribute tables);

- `flow_path`: the upstream and downstream lookup tables
  (`us_flowpaths`, `ds_flowpaths`);

- `pwise_dist`: the pairwise distance tables (`fcon_pwise_dist`,
  `funcon_pwise_dist`);

- `sample_points`: the sampling points as supplied and as snapped;

- `loi`: the layers of interest from
  [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md);

- `iDW`: the inverse distance weights from
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md);

- `meta`: metadata (`site_id_col`, `loi_meta`, `unnest_catchment`, ...).

## How the layers were made

A GeoPackage stores how its layers were made, in tables of the group
`meta`:

- `ihydro_versions`: the versions of ihydro (`ihydro`) and WhiteboxTools
  (`whitebox_tools`; `NA` for a step that does not use it) that ran each
  step (`step`, the name of the function). A step that is run again
  replaces its row;

- `flowdir_settings`: the settings of
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md);

- `pdist_settings`: the settings of
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md);

- `loi_meta`: the layers made by
  [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md);

- `weight_meta`: in a weight file, the function and the network that
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  made the weights with.

GeoPackages made by ihydro 0.2.2 and earlier do not have all of them.

## Link IDs

`read_ihydro()` returns `link_id` as text (character) from every layer
and table, whatever type it is stored with: link IDs are numbers in the
rasters and some layers, and links split at sampling points have
decimals (`"10.1"`), so text is the form that can be matched across
layers.

## See also

[print()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md),
[summary()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
and
[plot()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
for an overview of an `ihydro` object, and
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
to make one from a DEM.

## Examples

``` r
# \dontrun{
# A GeoPackage made from the example data
gpkg <- tempfile(fileext = ".gpkg")
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  output_filename = gpkg
)

# Later, or in a new session: open it again
hydro <- as.ihydro(gpkg)
hydro <- as_ihydro(gpkg) # the same

# Its layers, and the hydrology layers only
layers <- ihydro_layers(hydro)
layers
#>            layer_name data_type data_group
#> 1             dem_raw    Raster      hydro
#> 2           dem_final    Raster      hydro
#> 3              dem_d8    Raster      hydro
#> 4        dem_accum_d8    Raster      hydro
#> 5    dem_accum_d8_sca    Raster      hydro
#> 6      dem_streams_d8    Raster      hydro
#> 7  dem_streams_d8_sub    Raster      hydro
#> 8        ds_flowpaths     Table  flow_path
#> 9        us_flowpaths     Table  flow_path
#> 10  stream_links_attr     Table      hydro
#> 11 stream_points_attr     Table      hydro
#> 12   flowdir_settings     Table       meta
#> 13    ihydro_versions     Table       meta
#> 14        site_id_col     Table       meta
#> 15   unnest_catchment     Table       meta
#> 16     Subbasins_poly    Vector      hydro
#> 17       stream_lines    Vector      hydro
#> 18       stream_links    Vector      hydro
#> 19      stream_points    Vector      hydro
#> 20         DEM_Extent    Vector       meta
layers[layers$data_group == "hydro", ]
#>            layer_name data_type data_group
#> 1             dem_raw    Raster      hydro
#> 2           dem_final    Raster      hydro
#> 3              dem_d8    Raster      hydro
#> 4        dem_accum_d8    Raster      hydro
#> 5    dem_accum_d8_sca    Raster      hydro
#> 6      dem_streams_d8    Raster      hydro
#> 7  dem_streams_d8_sub    Raster      hydro
#> 10  stream_links_attr     Table      hydro
#> 11 stream_points_attr     Table      hydro
#> 16     Subbasins_poly    Vector      hydro
#> 17       stream_lines    Vector      hydro
#> 18       stream_links    Vector      hydro
#> 19      stream_points    Vector      hydro

# A raster, a vector layer and a table
flow_accumulation <- read_ihydro(hydro, "dem_accum_d8")
stream_lines <- read_ihydro(hydro, "stream_lines")
link_attributes <- read_ihydro(hydro, "stream_links_attr")
# }
```
