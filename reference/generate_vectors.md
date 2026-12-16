# Build the stream network: lines, links, points and subbasins

Turns the stream raster of
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
into an attributed stream network, and delineates the subbasin of every
stream link. Sampling points can be snapped to the network; they split
the link they fall on, and its subbasin. This is the second step of the
hydrology workflow.

## Usage

``` r
generate_vectors(
  input,
  extra_attr = c("link_slope", "cont_slope", "USChnLn_To", "Elevation", "StOrd_Hack",
    "StOrd_Str", "StOrd_Hort", "StOrd_Shr"),
  points = NULL,
  site_id_col = NULL,
  snap_distance = NULL,
  break_on_noSnap = TRUE,
  return_products = FALSE,
  temp_dir = NULL,
  compress = FALSE,
  verbose = FALSE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md).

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

- site_id_col:

  Character. Name of the column of `points` that holds the site IDs.
  Needed with `points`; it cannot be `"link_id"`.

- snap_distance:

  Numeric, or `NULL` (default) for no limit. The largest distance, in
  meters, a point may be moved to reach a stream.

- break_on_noSnap:

  Logical. What to do with points further than `snap_distance` from a
  stream: `TRUE` (default) stops with an error, `FALSE` drops them with
  a warning.

- return_products:

  Logical. If `TRUE`, the vector layers are also returned in the result
  (`stream_lines`, `stream_lines_virtual`, `links`, `points`,
  `snapped_points`, `original_points` and `subbasins`, as `sf` objects).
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

The `ihydro` object `input`. Its GeoPackage gains the layers

- `stream_lines`: one line per link, with `link_id`;

- `stream_lines_virtual`: only for networks with virtual streams: the
  lines along the virtual cells, one per link that has any, with
  `link_id` and `virt_lngth`;

- `stream_links`: the pour point (downstream-most cell) of every link,
  with `link_id`;

- `stream_points`: one point per stream cell, with `ID`;

- `Subbasins_poly`: the subbasin of every link, with `link_id` and
  `sbbsn_area`;

- `snapped_points` and `original_points`: with `points`, the sampling
  points on the network and as supplied;

  and the tables

- `stream_links_attr`: the attributes of every link, including its
  upstream and downstream links (`uslink_id*`, `dslink_id*`) and
  tributaries (`ustrib_id*`, `dstrib_id*`), and the site ID of links
  that end at a sampling point;

- `stream_points_attr`: the attributes of every stream cell;

- `site_id_col`: the name of the site ID column.

## Details

The stream network is split into links: the stretches of stream between
two confluences, or between a confluence and a channel head or the
outlet. The function

1.  identifies the links and computes their attributes with
    WhiteboxTools (link and tributary IDs, link class and length, the
    distance to the farthest channel head, and the attributes chosen
    with `extra_attr`);

2.  vectorises the links, and extracts the attributes of every stream
    cell;

3.  snaps `points` to the network and splits the links there (see
    below);

4.  finds the upstream and downstream links of every link from the D8
    flow directions;

5.  delineates the subbasin of every link, the area that drains to it
    without passing through another link.

See
[`vignette("network-terms")`](https://p-schaefer.github.io/ihydro/articles/network-terms.md)
for the layers and their columns.

## Sampling points

Each point of `points` is moved to the nearest stream cell within
`snap_distance`, and becomes the outlet (pour point) of a new link: the
link it falls on is split there. The new links have a `link_class` of 6
and a `link_type` of `"Sample Point"`, and `link_id`s with decimals. If
link 10 holds one sampling point, the stretch above the point is link
`10.1` and the stretch below it stays link `10`; with more points,
`10.1`, `10.2`, ... run from downstream to upstream. Each piece has its
own `link_lngth` and its own subbasin. Points that share a `site_id_col`
value are replaced by their centroid.

## Virtual streams

If the streams were traced from the heads of mapped streams
(`stream_heads` with `burn_streams` in
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)),
the network can contain *virtual* streams: stretches of the D8 flow
paths that are away from every mapped stream, where a flow path leaves
the mapped stream, crosses a gap in the mapping, or runs on below its
end. In networks trimmed to mapped streams (`stream_keep_thresh`), they
are the flow paths that connect a kept stream to the next kept stream
below it, or to the edge of the DEM. They are part of the network like
any other stream cell, so links, stream orders, lengths, subbasins and
distances include them, and they are flagged in the outputs:

- `stream_points_attr$virtual` is 1 for a virtual stream cell and 0
  otherwise;

- `stream_links_attr$virt_lngth` is the length of the virtual part of
  each link, in the units of `link_lngth` (0 for a link without virtual
  cells, `link_lngth` for a link that is virtual throughout);

- `stream_lines_virtual` has the lines along the virtual cells, for
  mapping.

Sampling points are not snapped to virtual stream cells. Other networks
have no virtual streams (`virtual` and `virt_lngth` are 0, and there is
no `stream_lines_virtual` layer). See
[`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md).

## See also

[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
for the previous step,
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
for the next one, and
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
for all of them in one call.

## Examples

``` r
# \dontrun{
flowdir <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  output_filename = tempfile(fileext = ".gpkg")
)

network <- generate_vectors(
  input = flowdir,
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE
)
#> Warning: Could not snap: 23, 30, 31, 59, 67

ihydro_layers(network)
#>            layer_name data_type    data_group
#> 1             dem_raw    Raster         hydro
#> 2           dem_final    Raster         hydro
#> 3              dem_d8    Raster         hydro
#> 4        dem_accum_d8    Raster         hydro
#> 5    dem_accum_d8_sca    Raster         hydro
#> 6      dem_streams_d8    Raster         hydro
#> 7  dem_streams_d8_sub    Raster         hydro
#> 8   stream_links_attr     Table         hydro
#> 9  stream_points_attr     Table         hydro
#> 10   flowdir_settings     Table          meta
#> 11    ihydro_versions     Table          meta
#> 12        site_id_col     Table          meta
#> 13     Subbasins_poly    Vector         hydro
#> 14       stream_lines    Vector         hydro
#> 15       stream_links    Vector         hydro
#> 16      stream_points    Vector         hydro
#> 17         DEM_Extent    Vector          meta
#> 18    original_points    Vector sample_points
#> 19     snapped_points    Vector sample_points

plot(sf::st_geometry(read_ihydro(network, "Subbasins_poly")), border = "grey70")
plot(sf::st_geometry(read_ihydro(network, "stream_lines")), col = "blue", add = TRUE)
plot(sf::st_geometry(read_ihydro(network, "snapped_points")), pch = 16, add = TRUE)

# }
```
