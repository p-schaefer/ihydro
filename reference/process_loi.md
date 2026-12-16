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

The variables of a raster are its layers, and keep their names. A
single-layer file whose layer has no name takes the name of the file (as
in
[`terra::rast()`](https://rspatial.github.io/terra/reference/rast.html)):
name the layer (`names(x) <- "slope"`) to get a readable variable name,
and readable column names from
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md).
The variables of a vector are the attributes chosen.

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

# A numeric layer: slope, from the DEM. The layer of the file has no name,
# and would be named after the (temporary) file: name it
dem_fp <- tempfile(fileext = ".tif")
slope_fp <- tempfile(fileext = ".tif")
terra::writeRaster(dem, dem_fp)
whitebox::wbt_slope(dem = dem_fp, output = slope_fp)
slope <- terra::rast(slope_fp)
names(slope) <- "slope"

# Categorical layers: a land cover raster and geology polygons
landcover <- ex_data("landuse_r.tif")
names(landcover) <- "LC"
lc_fp <- tempfile(fileext = ".tif")
terra::writeRaster(landcover, lc_fp)

loi <- process_loi(
  dem = dem,
  num_inputs = list(slope = slope),
  cat_inputs = list(
    landcover = lc_fp,
    geology = ex_data("geology.shp")
  ),
  # of the geology polygons, use the attribute GEO_NAME only
  variable_names = list(geology = "GEO_NAME"),
  output_filename = tempfile(fileext = ".gpkg")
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
#> 16           slope    Raster        loi
#> 17 ihydro_versions     Table       meta
#> 18        loi_meta     Table       meta
#> 19      DEM_Extent    Vector       meta
read_ihydro(loi, "loi_meta")
#> # A tibble: 16 × 3
#>    loi_lyr_nms loi_var_nms   loi_type
#>    <chr>       <chr>         <chr>   
#>  1 slope       slope         num_rast
#>  2 landcover   LC_1          cat_rast
#>  3 landcover   LC_2          cat_rast
#>  4 landcover   LC_3          cat_rast
#>  5 landcover   LC_4          cat_rast
#>  6 landcover   LC_5          cat_rast
#>  7 landcover   LC_6          cat_rast
#>  8 landcover   LC_7          cat_rast
#>  9 geology     GEO_NAME_CZfg cat_rast
#> 10 geology     GEO_NAME_CZbg cat_rast
#> 11 geology     GEO_NAME_CZam cat_rast
#> 12 geology     GEO_NAME_Km   cat_rast
#> 13 geology     GEO_NAME_CZg  cat_rast
#> 14 geology     GEO_NAME_CZve cat_rast
#> 15 geology     GEO_NAME_CZig cat_rast
#> 16 geology     GEO_NAME_CZlg cat_rast

# A numeric layer keeps its values; a categorical layer has one raster per
# class, 1 where the class is present (here class 5 of the land cover)
old_par <- par(mfrow = c(1, 2))
terra::plot(read_ihydro(loi, "slope"), main = "slope")
terra::plot(read_ihydro(loi, "LC_5"), col = "darkgreen", legend = FALSE, main = "LC_5")

par(old_par)
# }
```
