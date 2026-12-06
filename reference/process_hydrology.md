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
  threshold,
  burn_streams = NULL,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  min_length = NULL,
  depression_corr = c("fill", "breach", "none"),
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
  stream starts.

- burn_streams:

  Mapped streams to burn into the DEM: a file path, or an `sf`,
  `SpatVector` or `PackedSpatVector` of lines. `NULL` (default) for no
  burning. See the section on stream burning.

- burn_depth:

  Numeric, or `NULL` (default). Depth of the burn along `burn_streams`,
  in the elevation units of the DEM.

- burn_slope_dist:

  Numeric, or `NULL` (default). Distance from `burn_streams`, in meters,
  over which the sloped burn is applied.

- burn_slope_depth:

  Numeric, or `NULL` (default). Depth of the sloped burn at
  `burn_streams`, in the elevation units of the DEM.

- stream_keep_thresh:

  Numeric in (0, 1\], or `NULL` (default) to keep all DEM-derived
  streams. The overlap with `burn_streams` that a piece of a DEM-derived
  stream must exceed to be kept. Needs `burn_streams`. See the section
  on trimming.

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
  directions are derived: `"fill"` (default;
  [`whitebox::wbt_fill_depressions()`](https://whiteboxr.gishub.org/reference/wbt_fill_depressions.html)),
  `"breach"`
  ([`whitebox::wbt_breach_depressions()`](https://whiteboxr.gishub.org/reference/wbt_breach_depressions.html)),
  or `"none"` for a DEM that is already hydrologically conditioned.
  `NULL` is read as `"none"`.

- extra_attr:

  Character vector. Optional attributes to compute for every stream cell
  and link; any of

  - `"link_slope"`: average slope of the link;

  - `"cont_slope"`: slope of the stream at each cell;

  - `"USChnLn_To"`: total length of the channels upstream;

  - `"Elevation"`: elevation (`dem_final`);

  - `"StOrd_Hack"`, `"StOrd_Str"`, `"StOrd_Hort"`, `"StOrd_Shr"`: Hack,
    Strahler and Horton stream orders, and Shreve magnitude.

  Default: all of them.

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

With `stream_keep_thresh`, the DEM-derived streams are trimmed to those
that follow `burn_streams`. Flow direction, flow accumulation and
catchments remain those of the DEM. Where a stretch is trimmed away
below a kept stream, the D8 flow path across it is kept as a *virtual*
stream, so the network stays connected; see
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
and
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
if (FALSE) { # \dontrun{
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "hydro.gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE,
  pwise_dist = TRUE
)

# The layers of the GeoPackage, the size of the network, and a map of it
hydro
summary(hydro)
plot(hydro)

ihydro_layers(hydro)
} # }
```
