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
[`as.ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)).
The GeoPackage holds the rasters

- `dem_raw`: the input DEM;

- `dem_final`: the DEM after burning and depression correction;

- `dem_d8`: the D8 flow direction (WhiteboxTools pointer);

- `dem_accum_d8`: the D8 flow accumulation, in upstream cells;

- `dem_accum_d8_sca`: the D8 flow accumulation, as specific contributing
  area;

- `dem_streams_d8`: the streams extracted with `threshold`, or traced
  from `stream_heads` (less those shorter than `min_length`);

- `dem_streams_d8_sub`: the streams the network is built from. Without
  `stream_keep_thresh`, the same as `dem_streams_d8`; with it, the
  streams kept by the trimming and the virtual streams that connect
  them;

- `dem_streams_d8_virtual`: only with `stream_keep_thresh`, or for
  streams traced from `stream_heads` with `burn_streams`: the virtual
  stream cells of `dem_streams_d8_sub` (1; `NA` elsewhere);

  the polygon `DEM_Extent`, and the tables `flowdir_settings`
  (`setting`, `value`) and `ihydro_versions` (see
  [`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)).

## Details

The steps, in order: stream burning (with `burn_streams`), depression
correction (`depression_corr`), D8 flow direction and flow accumulation,
and the streams, which start either where the flow accumulation reaches
`threshold` or at given stream heads (`stream_heads`). The streams from
`threshold` can be trimmed to the mapped ones (`stream_keep_thresh`).

The settings that were used, including those that were estimated, are
stored in the table `flowdir_settings`. Of a `burn_streams` file it has
the name only, not the folder. Its row `network_fingerprint` identifies
the flow directions and the streams: with it,
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
can tell the weights of this network from those of another.

[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
reports the problems of a mapped stream layer before it is used here,
and
[`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
measures how well the derived streams follow it.

## Cells without elevation

The NoData cells of `dem` stay without a value in every layer, and are
an edge of the DEM: flow that reaches them ends there. Around a DEM cut
to a study area that is what is wanted. A NoData region inside the DEM
(a lake without elevation, a gap in the data) is an edge all the same: a
channel beside it can drain into it, against the way it was mapped, and
the streams above it are not connected to the streams below it.
`process_flowdir()` warns of such regions (a warning of class
`ihydro_enclosed_nodata`, with the largest regions and where they are),
and records their number and their cells in `flowdir_settings`
(`nodata_enclosed_regions`, `nodata_enclosed_cells`). It does not change
them: to let the flow cross a region, give its cells an elevation before
the DEM is used here. A region is enclosed when none of its cells,
joined to their neighbours in all eight directions, is on the edge of
the raster.

## Stream burning

With `burn_streams`, the DEM is lowered along the mapped streams before
the flow directions are derived. The three methods only use where the
lines are, so they do not depend on the direction the lines were
digitized in, and tolerate small gaps and braided channels.

- **Carving** (`burn_method = "carve"`): only the cells on the mapped
  streams are lowered, each as far as it needs to be and no further: to
  just below the ground next to it and the stream cells upstream of it.
  The DEM then falls all the way along the mapped streams, and no cell
  on them has lower ground beside it for the flow to leave to. A cell
  that already is the lowest ground, below the stream above it, is not
  changed; the embankment of a road the stream passes under is cut by
  its height; a stream mapped up the bank is cut down to the channel
  beside it. There is no depth or distance to set. Which way is
  downstream is found from the DEM: for every cell on the mapped
  streams, it is the way along them, to the edge of the DEM or to the
  lowest cell of its connected part of them, that climbs least.
  `flowdir_settings` records the share of the stream cells that were cut
  (`burn_carved_share`) and their mean and largest lowering
  (`burn_carved_mean`, `burn_carved_max`).

- **Sloped burn** (`burn_method = "slope"`): the ground within
  `burn_slope_dist` of a mapped stream is first lowered by
  `burn_slope_depth` on the stream, less with distance from it, and not
  at all at `burn_slope_dist`: by
  `burn_slope_depth * (1 - distance / burn_slope_dist)^burn_slope_shape`.
  The mapped streams are then carved as above. The slope leads the
  surface flow beside a mapped stream to it; it changes more of the DEM
  than carving alone. Left out, the width and the depth are set from the
  DEM:

  - `burn_slope_dist` is three cells: the narrowest slope that reaches
    beyond the cells beside the stream;

  - `burn_slope_depth` is estimated from the terrain across the mapped
    streams. For every cell on a mapped stream, the rise is how far it
    lies above the lowest ground beside it, within `burn_slope_dist`; it
    is 0 where the mapped stream already runs along the lowest ground.
    The depth is the one that leaves the stream lower than the cells
    next to it by the 90th percentile of the rises.

- **Trench burn** (`burn_method = "trench"`): the cells along the mapped
  streams are lowered by `burn_depth`, and the cells just beside them by
  one or two thirds of it. With `burn_slope_depth`, the ground within
  `burn_slope_dist` is first lowered by `burn_slope_depth` at the
  stream, decreasing linearly to 0 at `burn_slope_dist`. At least one of
  `burn_depth` and `burn_slope_depth` is needed. The burned DEM is then
  smoothed with
  [`whitebox::wbt_feature_preserving_smoothing()`](https://whiteboxr.gishub.org/reference/wbt_feature_preserving_smoothing.html).
  The trench holds the flow where it is deeper than the relief around
  the mapped streams.

Without `burn_method`, the method is the one whose settings are given:
the trench burn with `burn_depth`, the sloped burn with
`burn_slope_dist` or `burn_slope_depth` (and no `burn_depth`), and
carving otherwise. `burn_method = "none"` leaves the DEM as it is, and
uses `burn_streams` only for the stream heads and the virtual streams
(see below).

## Where the streams start

By default a stream starts where the flow accumulation reaches
`threshold`, wherever that is.

With `stream_heads`, the streams are instead the D8 flow paths from
given stream heads down to the edge of the DEM.
`stream_heads = "burn_streams"` uses the upstream ends of the mapped
streams, so that the network has the extent of the mapped one; a layer
of points gives the heads directly. `threshold` is not used. The ends of
`burn_streams` are found without regard to the direction the lines were
digitized in: every end that neither meets another line nor lies within
one cell of one is a stream head (see
[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md),
which lists them as free ends). An end that nearly touches another line,
as at a gap in the mapping, is not.

The traced streams follow the flow directions of the DEM, which need not
follow the mapped streams everywhere. With `burn_streams`, the stream
cells farther than `virtual_dist` from every mapped stream are *virtual*
streams: where the flow path leaves the mapped stream, crosses a gap in
the mapping, or runs on below its end. They are part of the network like
any other stream, are recorded in `dem_streams_d8_virtual`, and are
flagged by
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
in its outputs.

## Trimming to mapped streams

With `stream_keep_thresh`, the streams extracted with `threshold` are
trimmed to those that follow `burn_streams`, and `dem_streams_d8_sub`
holds what is kept. It works with every `burn_method`, but not with
`stream_heads`, whose streams already have the extent of the mapped
ones.

Each stream link of `dem_streams_d8` is cut into pieces of equal length,
as close to `chunk_size` meters as the length of the link allows (a link
shorter than 1.5 times `chunk_size` is one piece). A piece's overlap is
the share of its `stream_keep_dembuff` buffer that lies inside the
`stream_keep_burnbuff` buffer of `burn_streams`. Each link is trimmed
from its upstream end up to the first piece whose overlap exceeds
`stream_keep_thresh`; that piece and everything downstream of it on the
link are kept. Links without such a piece are dropped. Only use this
when `burn_streams` is accurate, and burned so that the extracted
streams line up with it.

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
[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
and
[`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
for the mapped streams,
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
and
[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
to access the results, and
[plot()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
to map them.

## Examples

``` r
# \dontrun{
flowdir <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  output_filename = tempfile(fileext = ".gpkg")
)

ihydro_layers(flowdir)
#>            layer_name data_type data_group
#> 1             dem_raw    Raster      hydro
#> 2           dem_final    Raster      hydro
#> 3              dem_d8    Raster      hydro
#> 4        dem_accum_d8    Raster      hydro
#> 5    dem_accum_d8_sca    Raster      hydro
#> 6      dem_streams_d8    Raster      hydro
#> 7  dem_streams_d8_sub    Raster      hydro
#> 8    flowdir_settings     Table       meta
#> 9     ihydro_versions     Table       meta
#> 10         DEM_Extent    Vector       meta
read_ihydro(flowdir, "flowdir_settings") # with what the burn carved
#> # A tibble: 8 × 2
#>   setting             value            
#>   <chr>               <chr>            
#> 1 burn_streams        <SpatVector>     
#> 2 burn_method         carve            
#> 3 depression_corr     breach           
#> 4 burn_carved_share   0.751066560299677
#> 5 burn_carved_mean    1.57290891212463 
#> 6 burn_carved_max     18.2183413394523 
#> 7 threshold           1000             
#> 8 network_fingerprint cefhdkjelmhb     

# The stream cells over the flow accumulation (log10 of the upstream cells)
plot(flowdir, background = "dem_accum_d8")


# Streams that start where the mapped streams do
traced <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  burn_streams = ex_data("streams.shp"),
  stream_heads = "burn_streams",
  output_filename = tempfile(fileext = ".gpkg")
)
assess_streams(traced, ex_data("streams.shp"))
#> Derived and mapped streams, within 60 map units
#> • Mapped streams with a derived stream: 98% of 728,900
#> • Derived streams along a mapped stream: 99% of 672,200
#> • Offset of the matched streams: median 13.8, 90th percentile 22.5
#> • Virtual streams: 5,495
#> Change of the DEM (burn and depression correction)
#> • Cells changed: 11%; mean change 0.161
#> • Largest: lowered by 18.7, raised by 1.92

# Keep only the streams from `threshold` that follow the mapped streams
trimmed <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 100L,
  burn_streams = ex_data("streams.shp"),
  stream_keep_thresh = 0.5,
  output_filename = tempfile(fileext = ".gpkg")
)
summary(trimmed) # with the length of the virtual streams
#> <ihydro> /tmp/Rtmpw32pKz/file2130264c6bc3.gpkg (2.6 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction
# }
```
