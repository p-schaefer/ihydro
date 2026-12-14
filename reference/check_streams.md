# Check mapped streams for problems

Looks for the defects of a mapped stream layer that matter when it is
used to build a stream network: ends that do not quite meet, lines that
cross or touch without a shared end, loops (braided channels), separate
parts, and lines digitized against the direction of the others. Nothing
is changed; the result says what was found and where.

## Usage

``` r
check_streams(streams, dem = NULL, tolerance = NULL)
```

## Arguments

- streams:

  Mapped streams: a file path, or an `sf`, `SpatVector` or
  `PackedSpatVector` of lines, in a projected CRS.

- dem:

  Optional DEM (a file path, or a `SpatRaster` or `PackedSpatRaster`).
  If given, the streams are projected to its CRS and clipped to its
  extent, as
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  does, and its elevations are used in the direction check.

- tolerance:

  Numeric. Distance, in map units, within which an end counts as nearly
  touching another line. Default: one cell of `dem`. Needed when `dem`
  is not given.

## Value

A list of class `ihydro_stream_check`, with a
[`print()`](https://rdrr.io/r/base/print.html) method:

- `summary`: a data frame with one row per check (`check`, `n`,
  `detail`);

- `lines`: an `sf` of the single lines, with `feature` (row of
  `streams`), `line_id`, `length`, `part` (connected part, with gaps and
  missing nodes treated as connections), `in_loop`, and `reversed` (`NA`
  where not assessed);

- `issues`: an `sf` of points, one per gap, missing node and crossing,
  with `issue`, `line_id`, `other_line_id` and `distance`;

- `ends`: an `sf` of points, one per line end that touches no other end,
  with `line_id`, `type` (`"free"`, `"gap"` or `"no_node"`) and `role`
  (`"head"` or `"outlet"`; `NA` unless `type` is `"free"`);

- `tolerance`.

## Details

Multi-part features are split into single lines first, and empty and
zero-length lines are dropped. Two lines are connected when they share
an end point exactly. The checks:

- **Gaps**: an end that touches no other line, but lies within
  `tolerance` of one. Lines that meet the line's other end are not
  counted, so a short headwater line is not a gap.

- **Missing nodes**: an end that lies on another line between that
  line's ends, so the other line is not split at the junction.

- **Crossings**: two lines that cross where neither ends.

- **Duplicates**: lines with the same geometry as an earlier line.

- **Loops**: lines that are part of a closed loop, as in a braided
  channel or around an island. A D8 flow direction cannot follow both
  sides of a loop.

- **Parts**: groups of lines that are not connected to the others,
  counted as the lines are, and again with gaps and missing nodes
  treated as connections.

- **Direction**: whether the lines are digitized downstream (from source
  to mouth) or upstream, and which lines run against the others. The
  outlet of each part is taken to be the node that the fewest lines
  point away from. With `dem`, the elevations at the ends of the lines
  decide whether the layer as a whole is digitized downstream or
  upstream; without it, the direction that most lines agree with is
  used. Lines in loops are not assessed.

Stream burning in
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
only uses where the lines are, so it tolerates all of these. They matter
for anything that follows the lines from end to end.

## See also

[`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
to compare a derived stream network with the mapped streams.

## Examples

``` r
# The south-west quarter of the example data
dem <- ex_data("elev_ned_30m.tif")
e <- terra::ext(dem)
quarter <- terra::ext(
  e$xmin, (e$xmin + e$xmax) / 2,
  e$ymin, (e$ymin + e$ymax) / 2
)
checked <- check_streams(
  streams = terra::crop(ex_data("streams.shp"), quarter),
  dem = terra::crop(dem, quarter)
)
checked
#> Mapped streams: 2798 lines, 230,823 map units, digitized downstream
#> Tolerance: 30 map units
#> ! 159 ends nearly touch another line (gaps)
#> ! 10 ends lie on another line that is not split there
#> ✔ No crossings
#> ✔ No duplicate lines
#> ! 23 loops (172 lines in loops)
#> ! 79 lines digitized against the others
#> ℹ 26 separate parts (54 before gaps and missing nodes are joined)
#> ℹ 1 multi-part feature split; 0 empty or zero-length lines dropped

# Where the problems are
plot(sf::st_geometry(checked$lines), col = "grey50")
plot(checked$issues["issue"], add = TRUE, pch = 19)

```
