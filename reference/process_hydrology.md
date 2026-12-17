# Build a stream network from a DEM in one call

Runs the hydrology workflow:
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
(flow direction, flow accumulation and streams),
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
(stream lines, links, sampling points and subbasins) and
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
(upstream and downstream flow paths, and optionally pairwise in-stream
distances). All results are written to one GeoPackage.

## Usage

``` r
process_hydrology(
  dem,
  output_filename,
  threshold = NULL,
  burn_streams = NULL,
  burn_method = NULL,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  burn_slope_shape = 2,
  stream_heads = NULL,
  virtual_dist = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  min_length = NULL,
  depression_corr = c("fill", "breach", "breach_least_cost", "none"),
  breach_dist = NULL,
  extra_attr = c("link_slope", "cont_slope", "USChnLn_To", "Elevation", "StOrd_Hack",
    "StOrd_Str", "StOrd_Hort", "StOrd_Shr"),
  points = NULL,
  snap_distance = NULL,
  break_on_noSnap = TRUE,
  site_id_col = NULL,
  pwise_dist = FALSE,
  pwise_all_links = FALSE,
  pwise_position = c("site_outlet", "midpoint", "outlet"),
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
)
```

## Arguments

- dem:

  The DEM: a file path, or a `SpatRaster` or `PackedSpatRaster`. It must
  have a projected CRS.

- output_filename:

  Character. Path of the GeoPackage to write. It must end in `.gpkg` and
  not exist yet.

- threshold:

  Integer. Flow accumulation (number of upstream cells) at which a
  stream starts. Not needed with `stream_heads`.

- burn_streams:

  Mapped streams to burn into the DEM: a file path, or an `sf`,
  `SpatVector` or `PackedSpatVector` of lines. `NULL` (default) for no
  burning. See the section on stream burning.

- burn_method:

  Character, or `NULL` (default). How `burn_streams` is burned:
  `"carve"`, `"slope"`, `"trench"`, or `"none"`. `NULL` is `"trench"`
  when `burn_depth` is given, `"slope"` when `burn_slope_dist` or
  `burn_slope_depth` is, and `"carve"` otherwise.

- burn_depth:

  Numeric, or `NULL` (default). Only for the trench burn: depth of the
  burn along `burn_streams`, in the elevation units of the DEM.

- burn_slope_dist:

  Numeric, or `NULL` (default). For the sloped and the trench burn:
  distance from `burn_streams`, in meters, over which the slope is
  applied. `NULL` is three cells for the sloped burn.

- burn_slope_depth:

  Numeric, or `NULL` (default). For the sloped and the trench burn:
  depth of the slope at `burn_streams`, in the elevation units of the
  DEM. `NULL` estimates it for the sloped burn.

- burn_slope_shape:

  Numeric \> 0. Only for the sloped burn: how the burn falls off with
  distance. 1 is a straight slope; above 1, the slope is steeper at the
  stream and levels off towards `burn_slope_dist`. Default 2.

- stream_heads:

  Where the streams start. `NULL` (default): where the flow accumulation
  reaches `threshold`. `"burn_streams"`: at the upstream ends of
  `burn_streams`. Or the stream heads themselves: a file path, or an
  `sf`, `SpatVector` or `PackedSpatVector` of points. See the section on
  where the streams start.

- virtual_dist:

  Numeric, or `NULL` (default) for two cells. Only with `stream_heads`
  and `burn_streams`: distance from the mapped streams, in meters,
  beyond which a traced stream cell is a virtual stream.

- stream_keep_thresh:

  Numeric in (0, 1\], or `NULL` (default) to keep all DEM-derived
  streams. The overlap with `burn_streams` that a piece of a DEM-derived
  stream must exceed to be kept. Needs `burn_streams`, and cannot be
  used with `stream_heads`. See the section on trimming.

- chunk_size:

  Numeric. Only used with `stream_keep_thresh`: length, in meters, of
  the pieces each DEM-derived stream link is cut into before its overlap
  with `burn_streams` is measured. Smaller pieces trim links more
  precisely; a piece is never shorter than one cell. Default 250.

- stream_keep_burnbuff:

  Numeric. Only used with `stream_keep_thresh`: half-width, in meters,
  of the buffer around `burn_streams` that a DEM-derived stream must
  fall into to count as overlapping. Larger values tolerate more
  positional error in `burn_streams`. Default 25.

- stream_keep_dembuff:

  Numeric. Only used with `stream_keep_thresh`: half-width, in meters,
  of the buffer around each DEM-derived stream piece; its share inside
  the `burn_streams` buffer is the piece's overlap. Default 1.

- min_length:

  Numeric, or `NULL` (default) to keep all streams. First order
  tributaries shorter than this, in meters, are removed
  ([`whitebox::wbt_remove_short_streams()`](https://whiteboxr.gishub.org/reference/wbt_remove_short_streams.html)).

- depression_corr:

  Character. How depressions in the DEM are removed before the flow
  directions are derived: `"fill"`
  ([`whitebox::wbt_fill_depressions()`](https://whiteboxr.gishub.org/reference/wbt_fill_depressions.html)),
  `"breach"`
  ([`whitebox::wbt_breach_depressions()`](https://whiteboxr.gishub.org/reference/wbt_breach_depressions.html)),
  `"breach_least_cost"`
  ([`whitebox::wbt_breach_depressions_least_cost()`](https://whiteboxr.gishub.org/reference/wbt_breach_depressions_least_cost.html),
  which breaches along the path that lowers the DEM least, and fills the
  depressions it cannot breach within `breach_dist`), or `"none"` for a
  DEM that is already hydrologically conditioned. Left out, it is
  `"breach"` after carving or a sloped burn, which change the DEM least
  that way, and `"fill"` otherwise. `NULL` is read as `"none"`.

- breach_dist:

  Numeric, or `NULL` (default) for 100. Only for
  `depression_corr = "breach_least_cost"`: the distance, in cells,
  within which a breach path is searched for.

- extra_attr:

  Character vector. Optional attributes to compute for every stream cell
  and link; any of

  - `"link_slope"`: average slope of the link;

  - `"cont_slope"`: slope of the stream at each cell;

  - `"USChnLn_To"`: total length of the channels upstream;

  - `"Elevation"`: elevation (`dem_final`);

  - `"StOrd_Hack"`, `"StOrd_Str"`, `"StOrd_Hort"`, `"StOrd_Shr"`: Hack,
    Strahler and Horton stream orders, and Shreve magnitude.

  Default: all of them. `character(0)` for none.
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  orders its work by `"USChnLn_To"`, or by the length of the farthest
  channel upstream without it.

- points:

  Sampling points to snap to the network: a file path, or an `sf`,
  `SpatVector` or `PackedSpatVector` of points. `NULL` (default) for
  none.

- snap_distance:

  Numeric, or `NULL` (default) for no limit. The largest distance, in
  meters, a point may be moved to reach a stream.

- break_on_noSnap:

  Logical. What to do with points further than `snap_distance` from a
  stream: `TRUE` (default) stops with an error, `FALSE` drops them with
  a warning.

- site_id_col:

  Character. Name of the column of `points` that holds the site IDs.
  Needed with `points`; it cannot be `"link_id"`.

- pwise_dist:

  Logical. If `TRUE`, pairwise in-stream distances are computed with
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md).
  Default `FALSE`.

- pwise_all_links:

  Logical. Only used with `pwise_dist`: if `TRUE`, distances are
  computed between all links; if `FALSE` (default), only from the links
  that end at a sampling point. Passed to
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md).

- pwise_position:

  Character. Only used with `pwise_dist`: where on each link the
  distances are measured from, `"site_outlet"` (default), `"midpoint"`
  or `"outlet"`. Passed to
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  as `position`.

- return_products:

  Logical. If `TRUE`, the products of the three steps are also returned
  in the result (see `return_products` of each). Default `FALSE`.

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- compress:

  Logical. If `TRUE`, the intermediate rasters written by WhiteboxTools
  are compressed. Default `FALSE`.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

## Value

An `ihydro` object: a list whose element `outfile` is the path of the
GeoPackage. The GeoPackage holds the layers and tables written by
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
and
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md).

## Details

The arguments are those of the three functions; their help pages
describe each step and the layers it writes.

With `stream_heads`, the streams are the D8 flow paths from given stream
heads (`"burn_streams"`: the upstream ends of the mapped streams) down
to the edge of the DEM, and `threshold` is not needed. Where such a flow
path is away from every mapped stream, it is a *virtual* stream; see
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
and
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md).

With `stream_keep_thresh`, the streams extracted with `threshold` are
trimmed to those that follow `burn_streams`. Flow direction, flow
accumulation and catchments remain those of the DEM. Where a stretch is
trimmed away below a kept stream, the D8 flow path across it is kept as
a virtual stream, so the network stays connected; see
[`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md).

## See also

[`vignette("ihydro")`](https://p-schaefer.github.io/ihydro/articles/ihydro.md)
for the whole workflow, and
[`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md)
for its steps.
[summary()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
and
[plot()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
for a first look at the result.
[`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md),
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
and
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
for what comes next.

## Examples

``` r
# \dontrun{
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = tempfile(fileext = ".gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE,
  pwise_dist = TRUE
)
#> Warning: Could not snap: 23, 30, 31, 59, 67

# The layers of the GeoPackage, the size of the network, and a map of it
hydro
#> <ihydro> /tmp/Rtmp0J0u7b/file212468a83cec.gpkg
#>   hydro (13):        dem_raw, dem_final, dem_d8, dem_accum_d8, dem_accum_d8_sca, dem_streams_d8, ... (7 more)
#>   sample_points (2): original_points, snapped_points
#>   flow_path (2):     ds_flowpaths, us_flowpaths
#>   pwise_dist (2):    fcon_pwise_dist, funcon_pwise_dist
#>   meta (6):          flowdir_settings, ihydro_versions, pdist_settings, site_id_col, unnest_catchment, DEM_Extent
#> See summary() for an overview, and read_ihydro() to read a layer.
summary(hydro)
#> <ihydro> /tmp/Rtmp0J0u7b/file212468a83cec.gpkg (4.4 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins, flow paths, pairwise distances
#> Stream network
#>   Links              154
#>   Outlets            17
#>   Stream cells       3,968
#>   Stream length      140.5 km
#>   Subbasin area      190.30 km2
#>   Sampling points    55 (site_id)
plot(hydro)


ihydro_layers(hydro)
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
# }
```
