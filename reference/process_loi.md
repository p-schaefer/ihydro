# Prepare landscape layers of interest

Brings landscape layers (layers of interest, LOI) onto the grid of the
DEM and stores them in a GeoPackage, ready to be summarised over
catchments with
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md).
Numeric and categorical layers, as rasters or vectors, can be mixed.

## Usage

``` r
process_loi(
  input = NULL,
  dem = NULL,
  clip_region = NULL,
  num_inputs = list(),
  cat_inputs = list(),
  output_filename = NULL,
  variable_names = NULL,
  return_products = FALSE,
  temp_dir = NULL,
  verbose = FALSE,
  overwrite = TRUE
)
```

## Arguments

- input:

  An `ihydro` object, or `NULL` (default). The layers are aligned with
  its `dem_final`, and written to its GeoPackage unless
  `output_filename` is given.

- dem:

  The DEM to align with, if `input` is `NULL`: a file path, or a
  `SpatRaster` or `PackedSpatRaster`.

- clip_region:

  Region to clip the layers to: a file path, or an `sf`, `SpatVector` or
  `SpatRaster`. `NULL` (default) for the extent of the DEM.

- num_inputs:

  Named list of numeric layers. Each element is a file path (`.tif` or
  `.shp`) or an `sf`, `SpatVector` or `SpatRaster`.

- cat_inputs:

  Named list of categorical layers, in the same forms. Names cannot be
  shared with `num_inputs`.

- output_filename:

  Character, or `NULL` (default) to write to the GeoPackage of `input`.
  Path of the GeoPackage to write; it must end in `.gpkg`. Needed if
  `input` is `NULL`.

- variable_names:

  Named list, or `NULL` (default) to use every layer or attribute of
  every input. For the inputs named in it, the layers (of rasters) or
  attributes (of vectors) to use.

- return_products:

  Logical. If `TRUE`, the processed layers are also returned in the
  result (`num_inputs` and `cat_inputs`, as `SpatRaster`s). Default
  `FALSE`.

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

- overwrite:

  Logical. If `TRUE` (default), layers that already exist in the
  GeoPackage are replaced.

## Value

An `ihydro` object (`input`, or one for `output_filename`). Its
GeoPackage gains one raster per layer, and the table `loi_meta`.

## Details

Each input is projected to the CRS of the DEM, clipped to `clip_region`,
and aligned with the DEM cells:

- **Numeric layers** (`num_inputs`) keep their values. Rasters are
  resampled bilinearly; vectors are rasterised by the value of each
  chosen attribute.

- **Categorical layers** (`cat_inputs`) become one raster per class,
  with 1 where the class is present. Rasters are resampled to the
  nearest neighbour; vectors are rasterised by the classes of each
  chosen attribute. The rasters are named `<variable>_<class>`.

Layers are processed in parallel over the workers of the current
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
and then written to the GeoPackage one after the other. The table
`loi_meta` lists the layers written (`loi_var_nms`), the input they came
from (`loi_lyr_nms`) and whether they are numeric or categorical
(`loi_type`).

## See also

[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
to summarise the layers over catchments, and
[`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md).

## Examples

``` r
# \dontrun{
dem <- ex_data("elev_ned_30m.tif")

# A numeric layer: slope, from the DEM
terra::writeRaster(dem, file.path(tempdir(), "dem.tif"), overwrite = TRUE)
whitebox::wbt_slope(
  dem = file.path(tempdir(), "dem.tif"),
  output = file.path(tempdir(), "slope.tif")
)

# Categorical layers: a land cover raster and geology polygons
landcover <- ex_data("landuse_r.tif")
names(landcover) <- "LC"
terra::writeRaster(landcover, file.path(tempdir(), "LC.tif"), overwrite = TRUE)

loi <- process_loi(
  dem = dem,
  num_inputs = list(slope = file.path(tempdir(), "slope.tif")),
  cat_inputs = list(
    landcover = file.path(tempdir(), "LC.tif"),
    geology = ex_data("geology.shp")
  ),
  # of the geology polygons, use the attribute GEO_NAME only
  variable_names = list(geology = "GEO_NAME"),
  output_filename = file.path(tempdir(), "loi.gpkg")
)
#> Warning: GDAL Error 1: sqlite3_exec(CREATE TABLE "LC_1" (id INTEGER PRIMARY KEY AUTOINCREMENT,zoom_level INTEGER NOT NULL,tile_column INTEGER NOT NULL,tile_row INTEGER NOT NULL,tile_data BLOB NOT NULL,UNIQUE (zoom_level, tile_column, tile_row));CREATE TRIGGER "LC_1_zoom_insert" BEFORE INSERT ON "LC_1" FOR EACH ROW BEGIN SELECT RAISE(ABORT, 'insert on table ''LC_1'' violates constraint: zoom_level not specified for table in gpkg_tile_matrix') WHERE NOT (NEW.zoom_level IN (SELECT zoom_level FROM gpkg_tile_matrix WHERE lower(table_name) = lower('LC_1'))) ; END; CREATE TRIGGER "LC_1_zoom_update" BEFORE UPDATE OF zoom_level ON "LC_1" FOR EACH ROW BEGIN SELECT RAISE(ABORT, 'update on table ''LC_1'' violates constraint: zoom_level not specified for table in gpkg_tile_matrix') WHERE NOT (NEW.zoom_level IN (SELECT zoom_level FROM gpkg_tile_matrix WHERE lower(table_name) = lower('LC_1'))) ; END; CREATE TRIGGER "LC_1_tile_column_insert" BEFORE INSERT ON "LC_1" FOR EACH ROW BEGIN SELECT RAISE(ABORT, 'inser [... truncated]
#> Warning: GDAL Error 1: Raster table LC_1 not correctly initialized due to missing call to SetGeoTransform()
#> Error in process_loi(dem = dem, num_inputs = list(slope = file.path(tempdir(),     "slope.tif")), cat_inputs = list(landcover = file.path(tempdir(),     "LC.tif"), geology = ex_data("geology.shp")), variable_names = list(geology = "GEO_NAME"),     output_filename = file.path(tempdir(), "loi.gpkg")): [writeRaster] failed writing GPKG file

ihydro_layers(loi)
#> Error: object 'loi' not found
read_ihydro(loi, "loi_meta")
#> Error: object 'loi' not found
# }
```
