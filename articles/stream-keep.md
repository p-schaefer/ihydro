# Trimming the stream network to mapped streams

> **Deprecated.** Trimming with `stream_keep_thresh` is deprecated, and
> will be removed. To build a network with the extent of the mapped
> streams, start the streams at their upstream ends instead, with
> `stream_heads = "burn_streams"` in
> [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
> and
> [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md):
> there is no threshold or overlap to choose, and the network is
> connected from the start. The trimming arguments described here still
> work (they are now passed in `...`), with a warning. Virtual streams
> remain: in a traced network they are the stream cells farther than
> `virtual_dist` from every mapped stream.

A stream network extracted from a DEM starts wherever flow accumulation
passes `threshold`. That puts a stream in every valley, whether or not
water runs there, and the mapped network you trust may differ: headwater
valleys without a channel, streams that infiltrate into groundwater,
tributaries buried under a city. With a mapped network as
`burn_streams`, `stream_keep_thresh` in
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
and
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
keeps only the DEM-derived streams that follow it.

Trimming changes which cells count as *streams*, and nothing else. Flow
direction, flow accumulation and the catchments derived from them remain
those of the DEM: water that reached a point before trimming still
reaches it. Two things follow from this, and they are what this article
is about:

- **Trimmed tributaries merge into the stream they joined.** Without the
  tributary there is no confluence, so the links above and below it
  become one longer link, and its subbasin takes in the tributary’s
  area.
- **Kept streams stay connected by virtual streams.** Where a stretch is
  trimmed away *below* a kept one, the water of the kept stretch still
  follows its D8 flow path. That path is kept in the network as a
  *virtual* stream, flagged in the outputs, so trimming never cuts the
  network into separate parts.

Only use trimming when `burn_streams` is accurate, and burned deeply
enough that the DEM streams line up with it.

## Setup

``` r

library(ihydro)
library(sf)
library(terra)
library(dplyr)
library(tidyr)
library(ggplot2)

future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_stream_keep")
dir.create(ex_loc, showWarnings = FALSE)

toy_dem <- ex_data("elev_ned_30m.tif")
mapped_streams <- ex_data("streams.shp")

# Colours used throughout
col_mapped <- "#f47230" # mapped streams (burn_streams)
col_kept <- "#257de0" # DEM streams kept by the trimming
col_virtual <- "#00b894" # virtual streams
col_dem <- "grey70" # untrimmed DEM streams

map_theme <- theme_void() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 11, margin = margin(b = 4))
  )
```

We build two networks from the same DEM and the same mapped streams,
with a stream initiation threshold of 100 cells and the mapped streams
burned 5 m deep: one **untrimmed**, for comparison, and one **trimmed**
with `stream_keep_thresh = 0.5`.

``` r

flowdir <- function(name, ...) {
  process_flowdir(
    dem = toy_dem,
    burn_streams = mapped_streams,
    burn_depth = 5,
    depression_corr = "breach",
    threshold = 100L,
    output_filename = file.path(ex_loc, paste0(name, ".gpkg")),
    ...
  )
}

fd_untrimmed <- flowdir("untrimmed")
fd_trimmed <- flowdir("trimmed", stream_keep_thresh = 0.5)

nets <- list(
  untrimmed = fd_untrimmed |> generate_vectors() |> trace_flowpaths(),
  trimmed = fd_trimmed |> generate_vectors() |> trace_flowpaths()
)
```

With
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md),
the trimmed network comes from a single call:

``` r

process_hydrology(
  dem = toy_dem,
  output_filename = file.path(ex_loc, "trimmed.gpkg"),
  burn_streams = mapped_streams,
  burn_depth = 5,
  depression_corr = "breach",
  threshold = 100L,
  stream_keep_thresh = 0.5
)
```

``` r

lines <- lapply(nets, read_ihydro, "stream_lines")
links <- lapply(nets, read_ihydro, "stream_links")
attrs <- lapply(nets, read_ihydro, "stream_links_attr")
subbasins <- lapply(nets, read_ihydro, "Subbasins_poly")
virtual_lines <- read_ihydro(nets$trimmed, "stream_lines_virtual")

mapped <- st_sf(
  geom = st_geometry(st_transform(st_as_sf(mapped_streams), st_crs(lines$untrimmed)))
)
```

## What trimming keeps

Over the whole study area: the untrimmed DEM network (grey), the DEM
streams kept with `stream_keep_thresh = 0.5` (blue), the virtual streams
that connect them (green) and the mapped streams (orange, dashed).

``` r

ggplot() +
  geom_sf(data = lines$untrimmed, colour = col_dem, linewidth = 0.3) +
  geom_sf(data = lines$trimmed, colour = col_kept, linewidth = 0.35) +
  geom_sf(data = virtual_lines, colour = col_virtual, linewidth = 0.8) +
  geom_sf(data = mapped, colour = col_mapped, linewidth = 0.25, linetype = "22") +
  map_theme
```

![](stream-keep_files/figure-html/unnamed-chunk-6-1.png)

The trimmed network is drawn over the untrimmed one, so the grey that
remains is what trimming removed: DEM streams with no mapped stream
along them. The mapped network also reaches past the DEM network in many
places (orange dashes beyond the ends of the blue lines): it extends
further up the valleys than a 100-cell threshold does. Trimming never
adds streams of its own; it keeps or drops DEM streams, and keeps the
flow paths between the kept ones.

``` r

len_km <- function(x) round(as.numeric(sum(st_length(x))) / 1000, 1)
```

Here the trimmed network has 406.6 of the 458 km of DEM streams, of
which 2.9 km are virtual. Zoomed in, with the three layers side by side:

``` r

centre <- st_centroid(st_as_sfc(st_bbox(lines$untrimmed)))
zoom <- st_bbox(st_buffer(centre, 2500))

panel_lines <- bind_rows(
  lines$untrimmed |> select() |> mutate(panel = "1. DEM streams"),
  mapped |> mutate(panel = "2. mapped streams"),
  lines$trimmed |> select() |> mutate(panel = "3. trimmed network")
) |>
  st_crop(zoom)

ggplot(panel_lines) +
  geom_sf(aes(colour = panel), linewidth = 0.5, show.legend = FALSE) +
  scale_colour_manual(values = c(col_dem, col_mapped, col_kept)) +
  facet_wrap(~panel) +
  coord_sf(datum = NA) +
  map_theme
```

![](stream-keep_files/figure-html/unnamed-chunk-8-1.png)

## How the overlap is measured

[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
decides what to keep link by link:

1.  Each link of the DEM network is cut into pieces of about
    `chunk_size` meters (default 250).
2.  Each piece is buffered by `stream_keep_dembuff` (default 1 m) on
    both sides, and the mapped streams by `stream_keep_burnbuff`
    (default 25 m). The *overlap* of a piece is the share of its buffer
    that lies inside the mapped-stream buffer.
3.  Going down the link from its upstream end, the first piece with an
    overlap above `stream_keep_thresh`, and everything below it on the
    link, are kept. The pieces above it are dropped, and so are links
    without any such piece.

A link is therefore trimmed back from its head until it meets the mapped
network, and the rest of it is kept, even where it strays from the
mapped streams further down. A link that only touches the mapped-stream
buffer, such as the last stretch of an unmapped tributary where it joins
a mapped stream, has no piece above the threshold and is dropped.

The left panel recomputes the overlap of each piece in a small window,
for illustration, with the same buffers and piece length. The right
panel is what
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
kept there (blue) and dropped (grey), and the virtual streams it added
(green; see below).

``` r

# Cut a line into pieces of about `len` meters
split_line <- function(g, len) {
  xy <- st_coordinates(g)[, 1:2]
  d <- c(0, cumsum(sqrt(rowSums(diff(xy)^2))))
  n <- max(1, round(max(d) / len))
  k <- pmin(floor(d[-length(d)] / (max(d) / n)), n - 1)
  lapply(split(seq_along(k), k), function(i) st_linestring(xy[c(i, max(i) + 1), ]))
}

dem_lines <- lines$untrimmed |>
  st_cast("MULTILINESTRING") |>
  st_cast("LINESTRING")

pieces <- st_sf(
  geom = st_sfc(
    unlist(lapply(st_geometry(dem_lines), split_line, len = 250), recursive = FALSE),
    crs = st_crs(dem_lines)
  )
) |>
  mutate(piece = row_number())

burn_buf <- st_union(st_buffer(st_geometry(mapped), 25, endCapStyle = "FLAT"))
piece_buf <- st_buffer(pieces, 1, endCapStyle = "FLAT")
inside <- st_intersection(piece_buf, burn_buf)

pieces <- pieces |>
  left_join(
    tibble(piece = inside$piece, inside_area = as.numeric(st_area(inside))),
    by = "piece"
  ) |>
  mutate(overlap = pmin(1, coalesce(inside_area, 0) / as.numeric(st_area(piece_buf))))
```

``` r

win <- st_bbox(st_buffer(centre, 1200))
panels <- c("overlap of each piece", "kept by process_flowdir()")
in_panel <- function(x, i) mutate(x, panel = factor(panels[i], panels))

ggplot() +
  geom_sf(data = in_panel(st_sf(geom = burn_buf), 1), fill = col_mapped, alpha = 0.2, colour = NA) +
  geom_sf(data = in_panel(st_crop(pieces, st_buffer(st_as_sfc(win), 300)), 1), aes(colour = overlap), linewidth = 1.1) +
  geom_sf(data = in_panel(lines$untrimmed, 2), colour = col_dem, linewidth = 0.8) +
  geom_sf(data = in_panel(lines$trimmed, 2), colour = col_kept, linewidth = 1.1) +
  geom_sf(data = in_panel(virtual_lines, 2), colour = col_virtual, linewidth = 1.1) +
  geom_sf(data = in_panel(mapped, 2), colour = col_mapped, linewidth = 0.3, linetype = "22") +
  scale_colour_gradient(
    low = "#c9ddf5", high = "#0b3a75", limits = c(0, 1),
    name = "Share of the piece's buffer inside the mapped-stream buffer (orange)",
    guide = guide_colourbar(title.position = "top", barwidth = unit(6, "cm"))
  ) +
  facet_wrap(~panel) +
  coord_sf(xlim = win[c(1, 3)], ylim = win[c(2, 4)], datum = NA, expand = FALSE) +
  map_theme
```

![](stream-keep_files/figure-html/unnamed-chunk-10-1.png)

The parameters, and what they change:

| Argument | Default | Effect of a larger value |
|----|----|----|
| `stream_keep_thresh` | `NULL` (no trimming) | a piece must follow the mapped streams more closely to be kept: less is kept |
| `stream_keep_burnbuff` | 25 m | tolerates more positional error in `burn_streams`: more is kept |
| `stream_keep_dembuff` | 1 m | wider piece buffers, so pieces slightly off the mapped stream score lower |
| `chunk_size` | 250 m | coarser trimming of link heads; faster |

### Choosing `stream_keep_thresh`

The overlaps of all pieces in the network, with three possible
thresholds:

``` r

ggplot(pieces, aes(overlap)) +
  geom_histogram(binwidth = 0.025, boundary = 0, fill = col_kept, colour = "white", linewidth = 0.3) +
  geom_vline(xintercept = c(0.1, 0.5, 0.9), linetype = "22", colour = "grey30") +
  annotate(
    "text", x = c(0.1, 0.5, 0.9), y = Inf, label = c("0.1", "0.5", "0.9"),
    vjust = 1.5, hjust = -0.2, size = 3.5, colour = "grey30"
  ) +
  scale_x_continuous(labels = scales::percent) +
  labs(x = "Overlap with the mapped-stream buffer", y = "Pieces") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](stream-keep_files/figure-html/unnamed-chunk-11-1.png)

Most pieces either follow a mapped stream closely or are nowhere near
one, so on this data the result barely depends on the threshold. How
much is kept at each:

``` r

thresh <- c(0.1, 0.5, 0.9)
fd_thresh <- lapply(thresh, function(t) {
  if (t == 0.5) {
    return(fd_trimmed)
  }
  flowdir(paste0("thresh_", t), stream_keep_thresh = t)
})

stream_cells <- function(x, layer) {
  r <- read_ihydro(x, layer)
  sum(values(r, mat = FALSE) > 0, na.rm = TRUE)
}
n_full <- stream_cells(fd_untrimmed, "dem_streams_d8")
n_network <- sapply(fd_thresh, stream_cells, "dem_streams_d8_sub")
n_virtual <- sapply(fd_thresh, stream_cells, "dem_streams_d8_virtual")

tibble(
  stream_keep_thresh = thresh,
  `stream cells kept` = n_network - n_virtual,
  `share of DEM stream cells` = scales::percent(`stream cells kept` / n_full, 0.1),
  `virtual stream cells added` = n_virtual
) |>
  knitr::kable()
```

| stream_keep_thresh | stream cells kept | share of DEM stream cells | virtual stream cells added |
|---:|---:|:---|---:|
| 0.1 | 11940 | 92.0% | 53 |
| 0.5 | 11448 | 88.2% | 79 |
| 0.9 | 10594 | 81.6% | 404 |

The threshold matters more when the mapped streams are offset from the
DEM valleys, so that many pieces overlap only partly; the code above can
be reused to look at the overlaps in your own data before choosing it.

## Trimmed tributaries merge into their parent stream

A link is the stretch of stream between two confluences. When a
tributary is trimmed away, the confluence where it joined is gone, and
the links above and below it become one. To find such links, we look up
the pour points of the untrimmed links that lie on each link of the
trimmed network:

``` r

cells_trimmed <- read_ihydro(nets$trimmed, "stream_points") |>
  left_join(
    read_ihydro(nets$trimmed, "stream_points_attr") |> select(ID, link_id, virtual),
    by = "ID"
  )

# the stream cell of the trimmed network under each untrimmed pour point
cell <- st_nearest_feature(links$untrimmed, cells_trimmed)
on_cell <- as.numeric(st_distance(links$untrimmed, cells_trimmed[cell, ], by_element = TRUE)) < 1

merged <- tibble(
  untrimmed_link = links$untrimmed$link_id[on_cell],
  link_id = cells_trimmed$link_id[cell[on_cell]]
) |>
  count(link_id, name = "untrimmed links")

merged |>
  count(`untrimmed links`, name = "links of the trimmed network") |>
  knitr::kable()
```

| untrimmed links | links of the trimmed network |
|----------------:|-----------------------------:|
|               1 |                          922 |
|               2 |                           61 |
|               3 |                            8 |
|               5 |                            1 |
|               6 |                            1 |

Most links of the trimmed network are a single link of the untrimmed
one; the others replace several. The one that replaces the most:

``` r

merged_id <- merged$link_id[which.max(merged$`untrimmed links`)]
n_merged <- max(merged$`untrimmed links`)
merged_subbasin <- subbasins$trimmed |> filter(link_id == merged_id)
box <- st_bbox(st_buffer(merged_subbasin, 150))

merge_panels <- c("untrimmed", "trimmed")
in_merge_panel <- function(x, i) {
  mutate(st_crop(x, box), panel = factor(merge_panels[i], merge_panels))
}

ggplot() +
  geom_sf(data = in_merge_panel(subbasins$untrimmed, 1), fill = NA, colour = "grey60", linewidth = 0.3) +
  geom_sf(data = in_merge_panel(subbasins$trimmed, 2), fill = NA, colour = "grey60", linewidth = 0.3) +
  geom_sf(data = in_merge_panel(merged_subbasin, 2), fill = col_kept, alpha = 0.15, colour = col_kept) +
  geom_sf(data = in_merge_panel(lines$untrimmed, 1), colour = "grey25", linewidth = 0.5) +
  geom_sf(data = in_merge_panel(lines$trimmed, 2), colour = "grey25", linewidth = 0.5) +
  geom_sf(data = in_merge_panel(lines$trimmed |> filter(link_id == merged_id), 2), colour = col_kept, linewidth = 1.1) +
  facet_wrap(~panel) +
  coord_sf(xlim = box[c(1, 3)], ylim = box[c(2, 4)], datum = NA, expand = FALSE) +
  map_theme
```

![](stream-keep_files/figure-html/unnamed-chunk-14-1.png)

Link 77 of the trimmed network (blue) runs through 6 links of the
untrimmed network. Its subbasin (shaded) is the union of their subbasins
and of the subbasins of the trimmed tributaries: the area that drains to
the link without passing through another link of the *trimmed* network.

Nothing is lost by the merge. Subbasins are delineated from the D8 flow
directions, so the trimmed tributaries still drain to the link at the
place where they joined it, and a sampling point placed on the link
(which splits it and its subbasin, see
[`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md))
gets exactly the area upstream of the point.

## Virtual streams

The trimming works on each link on its own. When a link in the middle of
the network has no piece that follows the mapped streams (the mapped
stream is interrupted there, or runs a little off the DEM valley), the
whole link is dropped, although links above it are kept. The kept part
above would then end without a downstream link, while its water still
reaches the streams below by D8 flow, and every catchment below would
miss the area above the break.

[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
therefore keeps the D8 flow path downstream of every kept stream cell,
down to the next kept stream or, if there is none, to the edge of the
DEM. The cells added this way are the **virtual streams**. They are
stream cells of the untrimmed DEM network, so the trimmed network
follows the structure of the DEM network wherever it has streams.

Up close, at the longest virtual stream: the untrimmed DEM streams
(light grey), the cells kept by trimming (dark grey) and the virtual
stream cells (green), with the mapped streams (orange, dashed).

``` r

longest <- virtual_lines |> slice_max(virt_lngth, n = 1, with_ties = FALSE)
close_box <- st_bbox(st_buffer(longest, 300))
close_ext <- ext(close_box[c(1, 3, 2, 4)])

cells_df <- function(r) {
  as.data.frame(crop(classify(r, cbind(0, NA)), close_ext), xy = TRUE, na.rm = TRUE)
}

tiles <- bind_rows(
  cells_df(read_ihydro(nets$trimmed, "dem_streams_d8") > 0) |> mutate(cells = "untrimmed DEM stream"),
  cells_df(read_ihydro(nets$trimmed, "dem_streams_d8_sub") > 0) |> mutate(cells = "kept by trimming"),
  cells_df(read_ihydro(nets$trimmed, "dem_streams_d8_virtual") > 0) |> mutate(cells = "virtual stream")
) |>
  mutate(cells = factor(cells, unique(cells)))

ggplot() +
  geom_tile(data = tiles, aes(x, y, fill = cells), width = 30, height = 30, colour = "white", linewidth = 0.3) +
  geom_sf(data = mapped, colour = col_mapped, linewidth = 0.5, linetype = "22") +
  scale_fill_manual(values = c("grey88", "grey45", col_virtual), name = "Stream cells") +
  coord_sf(xlim = close_box[c(1, 3)], ylim = close_box[c(2, 4)], datum = NA, expand = FALSE) +
  map_theme
```

![](stream-keep_files/figure-html/unnamed-chunk-15-1.png)

### How they are recorded

Virtual stream cells are part of `dem_streams_d8_sub`, the stream raster
the network is built from, so links, stream orders, lengths, subbasins
and distances all include them. They are flagged in four places:

| Where | What |
|----|----|
| `dem_streams_d8_virtual` (raster) | 1 on virtual stream cells, `NA` elsewhere |
| `stream_points_attr$virtual` | 1 for a virtual stream cell, 0 otherwise |
| `stream_links_attr$virt_lngth` | length of the virtual part of the link (m): 0 for a link without virtual cells, `link_lngth` for a link that is virtual throughout |
| `stream_lines_virtual` (lines) | the lines along the virtual cells, one per link that has any, for mapping |

[`summary()`](https://rspatial.github.io/terra/reference/summary.html)
reports the length of the virtual streams of a network (and
[`plot()`](https://rspatial.github.io/terra/reference/plot.html) draws
them in their own colour):

``` r

summary(nets$trimmed)
#> <ihydro> /tmp/RtmpPzzfeT/ihydro_stream_keep/trimmed.gpkg (8.2 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Steps run
#>                      flow direction, stream network, subbasins, flow paths
#> Stream network
#>   Links              993
#>   Outlets            29
#>   Stream cells       11,527
#>   Stream length      406.6 km
#>     of it virtual    2.9 km
#>   Subbasin area      195.20 km2
```

A virtual stream is not a link of its own. A link runs from one
confluence to the next, so a kept stretch and the virtual stream below
it are the same link, and `virt_lngth` says how much of it is virtual:

``` r

attrs$trimmed |>
  mutate(
    `virtual part` = case_when(
      virt_lngth == 0 ~ "none",
      virt_lngth >= link_lngth - 1e-6 ~ "the whole link",
      TRUE ~ "part of the link"
    )
  ) |>
  group_by(`virtual part`) |>
  summarise(
    links = n(),
    `length (km)` = round(sum(link_lngth) / 1000, 1),
    `virtual length (km)` = round(sum(virt_lngth) / 1000, 1)
  ) |>
  knitr::kable()
```

| virtual part     | links | length (km) | virtual length (km) |
|:-----------------|------:|------------:|--------------------:|
| none             |   983 |       402.7 |                 0.0 |
| part of the link |     4 |         3.1 |                 2.2 |
| the whole link   |     6 |         0.7 |                 0.7 |

The links with the longest virtual parts:

``` r

attrs$trimmed |>
  slice_max(virt_lngth, n = 5, with_ties = FALSE) |>
  transmute(
    link_id,
    `length (m)` = round(link_lngth),
    `virtual length (m)` = round(virt_lngth),
    `virtual share` = scales::percent(virt_lngth / link_lngth, 1),
    `Strahler order` = StOrd_Str
  ) |>
  knitr::kable()
```

| link_id | length (m) | virtual length (m) | virtual share | Strahler order |
|:--------|-----------:|-------------------:|:--------------|---------------:|
| 847     |       1546 |               1034 | 67%           |              2 |
| 940     |        816 |                816 | 100%          |              2 |
| 999     |        452 |                205 | 45%           |              4 |
| 1002    |        175 |                175 | 100%          |              2 |
| 980     |        170 |                170 | 100%          |              2 |

To work with the mapped reaches only, for example to predict only where
a stream was mapped, drop the virtual cells or the links that are mostly
virtual:

``` r

# stream cells on mapped reaches
read_ihydro(nets$trimmed, "stream_points_attr") |> filter(virtual == 0)

# links that are less than half virtual
read_ihydro(nets$trimmed, "stream_links_attr") |> filter(virt_lngth < 0.5 * link_lngth)
```

Sampling points given to
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
are never snapped to a virtual stream cell: they go to the nearest
stream cell that was kept.

## Catchments are those of the DEM

The catchment of a link is the union of the subbasins of the links
upstream of it. If the network is connected and follows the D8 flow
directions, that area equals the D8 catchment of the link’s pour point:
the flow accumulation there. We compare the two for every link of both
networks.

``` r

catchment_check <- function(x) {
  links <- read_ihydro(x, "stream_links")
  attr <- read_ihydro(x, "stream_links_attr")
  us <- read_ihydro(x, "us_flowpaths")
  acc <- read_ihydro(x, "dem_accum_d8")

  d8_area <- terra::extract(acc, terra::vect(links))[, 2] * prod(res(acc))
  us$area <- attr$sbbsn_area[match(us$origin_link_id, attr$link_id)]
  net_area <- tapply(us$area, us$pour_point_id, sum)

  tibble(
    link_id = links$link_id,
    d8_area = d8_area,
    network_area = as.numeric(net_area[as.character(links$link_id)]),
    missing = pmax(0, 1 - network_area / d8_area)
  )
}

checks <- bind_rows(lapply(nets, catchment_check), .id = "network") |>
  mutate(network = factor(network, names(nets)))
```

``` r

ggplot(checks, aes(d8_area / 1e6, network_area / 1e6)) +
  geom_abline(colour = "grey50", linewidth = 0.4) +
  geom_point(colour = col_kept, size = 1.6, alpha = 0.6, shape = 16) +
  scale_x_log10(labels = scales::label_number()) +
  scale_y_log10(labels = scales::label_number()) +
  facet_wrap(~network, nrow = 1) +
  labs(x = "D8 catchment (km²)", y = "Network catchment (km²)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](stream-keep_files/figure-html/unnamed-chunk-21-1.png)

``` r

checks |>
  group_by(network) |>
  summarise(
    links = n(),
    `missing > 1% of the D8 catchment` = sum(missing > 0.01, na.rm = TRUE),
    `largest share missing` = scales::percent(max(missing, na.rm = TRUE), 0.1)
  ) |>
  left_join(
    tibble(network = names(lines), `stream length (km)` = sapply(lines, len_km)),
    by = "network"
  ) |>
  knitr::kable()
```

| network | links | missing \> 1% of the D8 catchment | largest share missing | stream length (km) |
|:---|---:|---:|:---|---:|
| untrimmed | 1223 | 0 | 0.0% | 458.0 |
| trimmed | 993 | 0 | 0.0% | 406.6 |

Every link is on the 1:1 line in both networks. The trimmed network has
fewer and longer links, but each of them has the catchment the DEM gives
it. The same holds for everything computed from catchments
([`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md),
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md),
the shared-catchment proportions of
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)),
and, because the virtual streams are part of the network, for stream
orders, upstream channel lengths (`USChnLn_Fr`, `USChnLn_To`), in-stream
distances and spatial stream network models
([`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)).

## Networks trimmed by earlier versions

Before virtual streams (ihydro 0.1.2 and earlier), a trimmed network
could have gaps: a link that ended without a downstream link although
its water reached another link. ihydro 0.1.1 and 0.1.2 offered three
treatments for them (`stream_keep_connect = "reconnect"`, `"fill"` or
`"none"`); these arguments are gone, and the network is now always built
as described here.
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
warns when it is run on a GeoPackage whose trimmed network still has
gaps. Rerun
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
(or
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md))
to rebuild it.

Networks built without `stream_keep_thresh` have no virtual streams, and
are not affected.
