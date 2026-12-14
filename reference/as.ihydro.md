# Open an ihydro GeoPackage

Wraps the path of an existing ihydro GeoPackage in an `ihydro` object,
which can be passed to the other functions of the package. Use it to
continue with a GeoPackage made in an earlier session.

## Usage

``` r
as.ihydro(file)

as_ihydro(file)
```

## Arguments

- file:

  Character. Path of an existing GeoPackage (`.gpkg`).

## Value

An `ihydro` object: a list with the element `outfile`, the normalised
path of the GeoPackage.

## Details

An `ihydro` object does not hold the data: it is a list whose element
`outfile` is the path of the GeoPackage, and the layers are read from
the file when they are needed (see
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md)).
`as_ihydro()` is the same function under a snake case name.

## See also

[print()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md),
[summary()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
and
[plot()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
to look at the GeoPackage,
[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md)
and
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md)
for its contents, and
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
to make one from a DEM.

## Examples

``` r
# \dontrun{
hydro <- as.ihydro("path/to/hydro.gpkg")
#> Error in as.ihydro("path/to/hydro.gpkg"): `file` does not exist: path/to/hydro.gpkg

hydro # the layers, by group
#> Error: object 'hydro' not found
summary(hydro) # the size of the network, and the steps that were run
#> Error: object 'hydro' not found
plot(hydro) # a map of the network
#> Error: object 'hydro' not found

ihydro_layers(hydro)
#> Error: object 'hydro' not found

# the same
hydro <- as_ihydro("path/to/hydro.gpkg")
#> Error in as_ihydro("path/to/hydro.gpkg"): `file` does not exist: path/to/hydro.gpkg
# }
```
