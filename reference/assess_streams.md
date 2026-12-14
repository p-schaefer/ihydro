# Compare the derived streams with the mapped streams

Measures how well the stream network derived from the DEM follows a
mapped stream layer, and how much the DEM was changed to get there. Use
it to judge a stream burn, or to compare the settings of
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md).

## Usage

``` r
assess_streams(
  input,
  streams,
  tolerance = NULL,
  layer = c("dem_streams_d8_sub", "dem_streams_d8")
)
```

## Arguments

- input:

  An `ihydro` object from
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md).

- streams:

  Mapped streams: a file path, or an `sf`, `SpatVector` or
  `PackedSpatVector` of lines. Normally the `burn_streams` of
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md).

- tolerance:

  Numeric. Distance, in map units, within which a derived and a mapped
  stream count as the same stream. Default: two cells.

- layer:

  Character. The stream raster to assess: `"dem_streams_d8_sub"`
  (default; the streams the network is built from) or
  `"dem_streams_d8"`.

## Value

A list of class `ihydro_stream_assessment`, with a
[`print()`](https://rdrr.io/r/base/print.html) method:

- `summary`: a one-row data frame with

  - `mapped_length`, `mapped_matched`: length of the mapped streams, and
    the share of it with a derived stream within `tolerance`;

  - `stream_length`, `stream_matched`: length of the derived streams,
    and the share of it within `tolerance` of a mapped stream;

  - `offset_median`, `offset_p90`: median and 90th percentile of the
    distance from the matched mapped streams to the nearest derived
    stream cell;

  - `virtual_length`: length of the virtual streams (0 if there are
    none);

  - `dem_changed`: share of the DEM cells changed by more than 0.001;

  - `dem_mean_change`: mean absolute change, over all cells;

  - `dem_max_lowered`, `dem_max_raised`: the largest changes;

- `mapped_unmatched`: an `sf` of the stretches of mapped stream with no
  derived stream within `tolerance` (`feature`, `length`);

- `stream_unmatched`: an `sf` of the stretches of derived stream farther
  than `tolerance` from every mapped stream (`length`);

- `tolerance`.

## Details

The mapped streams are projected to the CRS of the network and clipped
to its extent. Two lengths are compared, each within `tolerance`:

- the share of the **mapped** stream length that has a derived stream
  cell within `tolerance` (measured to the cell centres); what is left
  over is mapped stream that the network misses;

- the share of the **derived** stream length that lies within
  `tolerance` of a mapped stream; what is left over is derived stream
  with no mapped stream beside it. This share is low, and not a fault,
  when the network is denser than the mapping.

The length of a derived stream is the length of the D8 steps out of its
cells, as in `link_lngth`.

These measure agreement with the mapped streams, not correctness: where
the mapped streams are wrong, a closer match is not a better network. A
deep burn always matches well, so the change of the DEM (`dem_final`
less `dem_raw`) is reported with it. That change includes the depression
correction.

## See also

[`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
for problems in the mapped streams themselves.

## Examples

``` r
# \dontrun{
flowdir <- process_flowdir(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  output_filename = file.path(tempdir(), "flowdir.gpkg")
)

assessed <- assess_streams(flowdir, ex_data("streams.shp"))
assessed
#> Derived and mapped streams, within 60 map units
#> • Mapped streams with a derived stream: 28% of 728,900
#> • Derived streams along a mapped stream: 99% of 140,500
#> • Offset of the matched streams: median 16.2, 90th percentile 41.7
#> Change of the DEM (burn and depression correction)
#> • Cells changed: 11%; mean change 0.161
#> • Largest: lowered by 18.7, raised by 1.92

# Mapped streams the network misses
plot(sf::st_geometry(assessed$mapped_unmatched), col = "red")

# }
```
