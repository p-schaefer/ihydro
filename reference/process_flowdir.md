# Derive flow direction, flow accumulation and streams from a DEM

Conditions a DEM (optional stream burning and depression correction),
derives D8 flow direction and flow accumulation from it, extracts the
streams, and writes the rasters to a new GeoPackage. This is the first
step of the hydrology workflow;
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
runs it together with
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
and
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md).

## Usage

``` r
process_flowdir(
  dem,
  threshold,
  burn_streams = NULL,
  stream_keep_thresh = NULL,
  chunk_size = 250,
  stream_keep_burnbuff = 25,
  stream_keep_dembuff = 1,
  burn_depth = NULL,
  burn_slope_dist = NULL,
  burn_slope_depth = NULL,
  min_length = NULL,
  depression_corr = c("fill", "breach", "none"),
  output_filename,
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

- threshold:

  Integer. Flow accumulation (number of upstream cells) at which a
  stream starts.

- burn_streams:

  Mapped streams to burn into the DEM: a file path, or an `sf`,
  `SpatVector` or `PackedSpatVector` of lines. `NULL` (default) for no
  burning. See the section on stream burning.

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

- burn_depth:

  Numeric, or `NULL` (default). Depth of the burn along `burn_streams`,
  in the elevation units of the DEM.

- burn_slope_dist:

  Numeric, or `NULL` (default). Distance from `burn_streams`, in meters,
  over which the sloped burn is applied.

- burn_slope_depth:

  Numeric, or `NULL` (default). Depth of the sloped burn at
  `burn_streams`, in the elevation units of the DEM.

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

- output_filename:

  Character. Path of the GeoPackage to write. It must end in `.gpkg` and
  not exist yet.

- return_products:

  Logical. If `TRUE`, the rasters are also returned in the result, as
  `PackedSpatRaster`s named after their files (`dem_d8.tif`, ...).
  Default `FALSE`.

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
GeoPackage (see
[`as.ihydro()`](https://p-schaefer.github.io/ihydro/reference/as.ihydro.md)).
The GeoPackage holds the rasters

- `dem_raw`: the input DEM;

- `dem_final`: the DEM after burning and depression correction;

- `dem_d8`: the D8 flow direction (WhiteboxTools pointer);

- `dem_accum_d8`: the D8 flow accumulation, in upstream cells;

- `dem_accum_d8_sca`: the D8 flow accumulation, as specific contributing
  area;

- `dem_streams_d8`: the streams extracted with `threshold` (and
  `min_length`);

- `dem_streams_d8_sub`: the streams the network is built from. Without
  `stream_keep_thresh`, the same as `dem_streams_d8`; with it, the
  streams kept by the trimming and the virtual streams that connect
  them;

- `dem_streams_d8_virtual`: only with `stream_keep_thresh`: the virtual
  stream cells of `dem_streams_d8_sub` (1; `NA` elsewhere);

  and the polygon `DEM_Extent`.

## Details

The steps, in order: stream burning (with `burn_streams`), depression
correction (`depression_corr`), D8 flow direction and flow accumulation,
stream extraction (`threshold`, `min_length`), and trimming of the
streams to the mapped ones (with `stream_keep_thresh`).

## Stream burning

With `burn_streams`, the DEM is lowered along the mapped streams before
the flow directions are derived, in one or both of two ways. At least
one of `burn_depth` and `burn_slope_depth` is needed.

- **Sloped burn** (`burn_slope_depth`, `burn_slope_dist`): cells within
  `burn_slope_dist` of a mapped stream are lowered by `burn_slope_depth`
  at the stream, decreasing linearly to 0 at `burn_slope_dist`. This
  directs surface flow to the nearest mapped stream.

- **Burn along the lines** (`burn_depth`): the cells along the mapped
  streams are lowered by `burn_depth`, and the cells just beside them by
  one or two thirds of it, so the burned channel has sloping sides.

The burned DEM is then smoothed with
[`whitebox::wbt_feature_preserving_smoothing()`](https://whiteboxr.gishub.org/reference/wbt_feature_preserving_smoothing.html).

## Trimming to mapped streams

With `stream_keep_thresh`, `dem_streams_d8_sub` keeps only the
DEM-derived streams that follow `burn_streams`. Each stream link of
`dem_streams_d8` is cut into pieces of equal length, as close to
`chunk_size` meters as the length of the link allows (a link shorter
than 1.5 times `chunk_size` is one piece). A piece's overlap is the
share of its `stream_keep_dembuff` buffer that lies inside the
`stream_keep_burnbuff` buffer of `burn_streams`. Each link is trimmed
from its upstream end up to the first piece whose overlap exceeds
`stream_keep_thresh`; that piece and everything downstream of it on the
link are kept. Links without such a piece are dropped. Only use this
when `burn_streams` is accurate, and burned deeply enough that the
extracted streams line up with it.

Trimming changes only which cells count as streams. Flow direction, flow
accumulation and the catchments derived from them are those of the DEM,
as without trimming:

- Where a whole tributary is trimmed away, the stream it joined has no
  confluence there any more. The links above and below the former
  confluence become one link, and its subbasin includes the area of the
  trimmed tributary.

- Where a stretch is trimmed away *below* a kept one (mapped streams
  interrupted by infiltration or buried in urban areas, or mapped a
  little off the DEM valley), the water of the kept stretch still
  follows its D8 flow path. That path, down to the next kept stream or
  to the edge of the DEM, is put back into `dem_streams_d8_sub` as a
  *virtual* stream, so the network is never cut into separate parts. The
  virtual cells are recorded in `dem_streams_d8_virtual`, and
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  flags them in its outputs.

See
[`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md)
for a worked example.

## See also

[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
for the whole workflow in one call,
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
for the next step,
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md)
and
[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md)
to access the results, and
[plot()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
to map them.

## Examples

``` r
if (FALSE) { # \dontrun{
flowdir <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  output_filename = file.path(tempdir(), "flowdir.gpkg")
)

ihydro_layers(flowdir)

# The stream cells over the flow accumulation (log10 of the upstream cells)
plot(flowdir, background = "dem_accum_d8")

# Keep only the DEM streams that follow the mapped streams
trimmed <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 100L,
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  depression_corr = "breach",
  stream_keep_thresh = 0.5,
  output_filename = file.path(tempdir(), "flowdir_trimmed.gpkg")
)
summary(trimmed) # with the length of the virtual streams
} # }
```
