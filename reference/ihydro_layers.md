# List the layers of an ihydro GeoPackage

Lists every raster, vector layer and table in the GeoPackage of an
`ihydro` object, with the group it belongs to. Use it to see what has
been computed so far, and for the layer names to give to
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md).

## Usage

``` r
ihydro_layers(input)
```

## Arguments

- input:

  An `ihydro` object.

## Value

A data frame with one row per layer:

- `layer_name`: the name of the layer in the GeoPackage;

- `data_type`: `"Raster"`, `"Vector"` or `"Table"`;

- `data_group`: the group (see Details).

## Details

The groups (`data_group`):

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

## See also

[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md)
to read a layer,
[`as.ihydro()`](https://p-schaefer.github.io/ihydro/reference/as.ihydro.md)
to open a GeoPackage, and
[print()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
and
[summary()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
for an overview of one.

## Examples

``` r
# \dontrun{
hydro <- as.ihydro("path/to/hydro.gpkg")
#> Error in as.ihydro("path/to/hydro.gpkg"): `file` does not exist: path/to/hydro.gpkg

ihydro_layers(hydro)
#> Error: object 'hydro' not found

# The hydrology layers only
layers <- ihydro_layers(hydro)
#> Error: object 'hydro' not found
layers[layers$data_group == "hydro", ]
#> Error: object 'layers' not found
# }
```
