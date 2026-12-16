# Stream network terminology

This article explains the identifiers and attributes that **ihydro**
attaches to a stream network: what a *link*, a *tributary*, a *pour
point* are, and what columns such as `uslink_id1`, `dslink_id1`,
`trib_id` or `USChnLn_Fr` hold. Each term is shown on a small part of
the example network.

## Setup

A network with a fairly high stream threshold, so that the maps stay
legible, and the example sampling sites:

``` r

library(ihydro)
library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)

future::plan(future::multisession(workers = min(4, future::availableCores())))

hydro_out <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "network_terms.gpkg"),
  burn_streams = ex_data("streams.shp"),
  threshold = 500L,
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250L,
  break_on_noSnap = FALSE
)

lines <- read_ihydro(hydro_out, "stream_lines")
links <- read_ihydro(hydro_out, "stream_links")
attrs <- read_ihydro(hydro_out, "stream_links_attr")
subbasins <- read_ihydro(hydro_out, "Subbasins_poly")
sites <- read_ihydro(hydro_out, "snapped_points")

# Stream points: one per stream cell, with per-cell attributes
cells <- read_ihydro(hydro_out, "stream_points") |>
  left_join(read_ihydro(hydro_out, "stream_points_attr"), by = "ID")
```

Helpers for the maps below:

``` r

pal <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#6a4ce2", "#ec4647", "#008a17")

map_theme <- theme_void() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 11, margin = margin(b = 4))
  )

zoom_to <- function(x, buffer = 150) {
  bb <- st_bbox(st_buffer(st_union(x), buffer))
  coord_sf(xlim = bb[c(1, 3)], ylim = bb[c(2, 4)], datum = NA, expand = FALSE)
}

# Label each line half way along it, and a little to one side of it, so that
# the label does not cover the line. Of the two sides, the label goes to the
# one with more room: the one farther from the other lines. `offset` is the
# distance from the line (default: 4% of the extent of `x`). The labels are
# aligned (`hjust`) so that they extend away from their line.
line_labels <- function(x, col, offset = NULL) {
  geom <- st_geometry(x)
  at <- function(share) {
    pts <- suppressWarnings(st_line_sample(geom, sample = share)) |> st_cast("POINT")
    st_coordinates(pts)[, 1:2, drop = FALSE]
  }
  if (is.null(offset)) {
    bb <- st_bbox(geom)
    offset <- 0.04 * max(bb[3] - bb[1], bb[4] - bb[2])
  }
  # the direction of the line at its middle, and the direction across it
  along <- at(0.55) - at(0.45)
  along <- along / pmax(sqrt(rowSums(along^2)), 1e-9)
  across <- cbind(along[, 2], -along[, 1])
  across <- across * ifelse(across[, 1] < 0, -1, 1) # towards the east
  as_points <- function(xy) st_as_sf(as.data.frame(xy), coords = 1:2, crs = st_crs(x)) |> st_geometry()
  east <- as_points(at(0.5) + offset * across)
  west <- as_points(at(0.5) - offset * across)

  # distance from each side to the nearest of the other lines
  shape <- st_as_text(geom)
  others <- geom[!duplicated(shape)]
  room <- function(pts) {
    d <- matrix(as.numeric(st_distance(pts, others)), nrow = length(pts))
    d[cbind(seq_along(pts), match(shape, shape[!duplicated(shape)]))] <- Inf
    apply(d, 1, min)
  }
  to_east <- room(east) >= room(west)

  labels <- st_drop_geometry(x)
  labels$label <- as.character(x[[col]])
  labels$hjust <- ifelse(to_east, 0, 1)
  pts <- east
  pts[!to_east] <- west[!to_east]
  st_sf(labels, geometry = pts)
}
```

## Links, pour points and subbasins

The stream network is split into **links** (also called reaches or
segments): the stretches of stream between two confluences, or between a
confluence and a channel head or outlet. Each has a `link_id`.

The layers describe the links in different ways:

| Layer | One row per | Geometry |
|----|----|----|
| `stream_lines` | link | the link’s line |
| `stream_lines_virtual` | link with virtual stream cells | the line along those cells (only in networks with virtual streams: those traced from `stream_heads` with `burn_streams`, or trimmed with `stream_keep_thresh`; see [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md) and [`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md)) |
| `stream_links` | link | the link’s **pour point**: its downstream-most stream cell |
| `stream_points` | stream cell | the cell centre |
| `Subbasins_poly` | link | the **subbasin**: the area draining directly to the link, not through another link |
| `Catchment_poly` | requested link | the **catchment**: the link’s subbasin and all subbasins upstream of it (made by [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)) |

and the attribute tables:

| Table | One row per | Holds |
|----|----|----|
| `stream_links_attr` | link | the attributes of the link at its pour point, and its upstream and downstream links |
| `stream_points_attr` | stream cell | the attributes of each stream cell |

We look at one **focal link**: a link with two upstream links and a
downstream link, whose catchment holds a handful of links. Of the links
that qualify, we take the one whose four links are easiest to see on the
maps: the shortest of the four is as long as possible.

``` r

us_cols <- grep("^uslink_id", names(attrs), value = TRUE)
us_flow <- read_ihydro(hydro_out, "us_flowpaths")
n_upstream <- table(us_flow$pour_point_id)
length_of <- function(id) attrs$link_lngth[match(id, attrs$link_id)]

focal <- attrs |>
  filter(
    rowSums(!is.na(across(all_of(us_cols)))) == 2,
    !is.na(dslink_id1),
    as.integer(n_upstream[link_id]) %in% 5:9
  ) |>
  mutate(shortest = pmin(
    length_of(link_id), length_of(uslink_id1), length_of(uslink_id2), length_of(dslink_id1)
  )) |>
  slice_max(shortest, n = 1, with_ties = FALSE)

focal_id <- focal$link_id
down_id <- as.character(focal$dslink_id1)
up_ids <- as.character(unlist(focal[us_cols]))
up_ids <- up_ids[!is.na(up_ids)]

focal_catchment <- get_catchment(hydro_out, link_id = down_id)
focal_streams <- lines |>
  filter(link_id %in% us_flow$origin_link_id[us_flow$pour_point_id == down_id])
area_box <- st_buffer(focal_catchment, 200)
near <- function(x) st_filter(x, area_box)
```

The four layers around it, in the catchment of the link below it:

``` r

layer_panels <- c("stream_lines", "stream_links\n(pour points)", "stream_points\n(cells)", "Subbasins_poly")
in_panel <- function(x, i) mutate(x, panel = factor(layer_panels[i], layer_panels))
ln <- near(lines)

ggplot() +
  geom_sf(data = in_panel(filter(subbasins, link_id %in% ln$link_id), 4), aes(fill = link_id), colour = "white", linewidth = 0.4, alpha = 0.6, show.legend = FALSE) +
  geom_sf(data = bind_rows(lapply(1:4, function(i) in_panel(select(ln, link_id), i))), colour = "grey55", linewidth = 0.4) +
  geom_sf(data = in_panel(ln, 1), aes(colour = link_id), linewidth = 1.1, show.legend = FALSE) +
  geom_sf(data = in_panel(near(links), 2), size = 2.2, colour = "#ec4647") +
  geom_sf(data = in_panel(near(cells), 3), size = 0.5, colour = "#257de0") +
  scale_colour_manual(values = rep(pal, length.out = nrow(ln))) +
  scale_fill_manual(values = rep(pal, length.out = nrow(near(subbasins)))) +
  facet_wrap(~panel, nrow = 2) +
  zoom_to(focal_catchment) +
  map_theme
```

![](network-terms_files/figure-html/unnamed-chunk-5-1.png)

## `link_id`, upstream and downstream links

Each row of `stream_links_attr` lists the links that flow into the link
(`uslink_id1`, `uslink_id2`, …: one column per upstream link, as many
columns as the largest confluence needs) and the link it flows into
(`dslink_id1`). Headwater links have no upstream link; outlet links have
no downstream link (`NA`).

``` r

roles <- tibble(
  link_id = c(focal_id, up_ids, down_id),
  role = c("focal link", paste0("uslink_id", seq_along(up_ids)), "dslink_id1")
) |>
  mutate(role = factor(role, unique(role)))

role_lines <- lines |> inner_join(roles, by = "link_id")

ggplot() +
  geom_sf(data = near(lines), colour = "grey75", linewidth = 0.5) +
  geom_sf(data = role_lines, aes(colour = role), linewidth = 1.6) +
  geom_sf(data = links |> filter(link_id %in% roles$link_id), size = 2.4, colour = "black") +
  geom_sf_label(data = line_labels(role_lines, "link_id"), aes(label = label, hjust = hjust), size = 3.2, label.size = 0.2) +
  scale_colour_manual(values = pal[c(1, 2, 3, 6)], name = NULL) +
  zoom_to(role_lines, 300) +
  map_theme
```

![](network-terms_files/figure-html/unnamed-chunk-6-1.png)

The black dots are the links’ pour points, at their downstream ends. The
row of the focal link:

``` r

attrs |>
  filter(link_id == focal_id) |>
  select(link_id, trib_id, any_of(us_cols), dslink_id1, starts_with("ustrib_id"), dstrib_id1) |>
  knitr::kable()
```

| link_id | trib_id | uslink_id1 | uslink_id2 | dslink_id1 | ustrib_id1 | ustrib_id2 | dstrib_id1 |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 132 | 102 | 103 | 124 | 122 | 103 | 102 | 102 |

`dslink_id1` of the upstream links is the focal link, and `uslink_id*`
of the downstream link includes it.

## `trib_id`: tributaries

A **tributary** is a continuous flow path made of several links.
`trib_id` follows the main stem upstream: at each confluence, the branch
with the longest channel upstream keeps the `trib_id` of the stem below,
and the other branch starts a new one. `ustrib_id*` and `dstrib_id1` are
the tributaries upstream and downstream of a link, like `uslink_id*` and
`dslink_id1`.

``` r

trib_lines <- near(lines) |>
  left_join(attrs |> select(link_id, trib_id), by = "link_id") |>
  mutate(trib_id = factor(trib_id))

trib_labels <- trib_lines |>
  group_by(trib_id) |>
  summarise(geom = st_union(geom)) |>
  st_cast("MULTILINESTRING") |>
  st_line_merge() |>
  st_cast("MULTILINESTRING") |>
  st_cast("LINESTRING", warn = FALSE) |>
  group_by(trib_id) |>
  slice_max(st_length(geom), n = 1, with_ties = FALSE) |>
  ungroup()

ggplot() +
  geom_sf(data = trib_lines, aes(colour = trib_id), linewidth = 1.3, show.legend = FALSE) +
  geom_sf_label(data = line_labels(trib_labels, "trib_id"), aes(label = label, hjust = hjust), size = 3, label.size = 0.2) +
  scale_colour_manual(values = rep(pal, length.out = nlevels(trib_lines$trib_id))) +
  zoom_to(focal_streams, 300) +
  map_theme
```

![](network-terms_files/figure-html/unnamed-chunk-8-1.png)

Each colour is one tributary, labelled with its `trib_id`. The focal
link is on tributary 102. Of its two upstream links, link 124 continues
tributary 102, and link 103 starts tributary 103. At a confluence, the
branch with the longer channel upstream carries the `trib_id` of the
stem below: here `USChnLn_Fr` is 2.6 km for link 124 and 0.8 km for link
103. The downstream link is on tributary 102.

## `link_class` and `link_type`

`stream_points_attr` classifies every stream cell (`link_class`, with
its name in `link_type`), following WhiteboxTools’ stream link classes.
Sampling points inserted into the network (see below) get class 6:

| `link_class` | `link_type` | Stream cells |
|----|----|----|
| 1 | Exterior Link | on a link without upstream links (a headwater link) |
| 2 | Interior Link | on a link between two confluences |
| 3 | Source Node (head water) | the first cell of a headwater link: a channel head |
| 4 | Link Node | where links meet: a confluence |
| 5 | Sink Node | the last cell of the network: an outlet |
| 6 | Sample Point | a sampling site inserted into the network |

``` r

cell_types <- near(cells) |>
  mutate(link_type = factor(link_type, c("Exterior Link", "Interior Link", "Source Node (head water)", "Link Node", "Sink Node", "Sample Point"))) |>
  arrange(link_type) # nodes on top

ggplot() +
  geom_sf(data = near(lines), colour = "grey80", linewidth = 0.4) +
  geom_sf(data = cell_types, aes(colour = link_type, size = link_type)) +
  scale_colour_manual(values = c(pal[c(1, 3, 2, 6, 7, 4)]), name = NULL) +
  scale_size_manual(values = c(0.6, 0.6, 2.6, 2.6, 2.6, 2.6), name = NULL) +
  zoom_to(focal_streams, 300) +
  map_theme +
  guides(colour = guide_legend(nrow = 2), size = guide_legend(nrow = 2))
```

![](network-terms_files/figure-html/unnamed-chunk-10-1.png)

The class of the pour point is the one in `stream_links_attr`. Over the
whole network:

``` r

cells |>
  st_drop_geometry() |>
  count(link_class, link_type, name = "stream cells") |>
  left_join(
    attrs |> count(link_class, name = "links (class at the pour point)"),
    by = "link_class"
  ) |>
  knitr::kable()
```

| link_class | link_type | stream cells | links (class at the pour point) |
|---:|:---|---:|---:|
| 1 | Exterior Link | 3121 | 104 |
| 2 | Interior Link | 2124 | 86 |
| 3 | Source Node (head water) | 117 | 1 |
| 4 | Link Node | 96 | 1 |
| 5 | Sink Node | 22 | 22 |
| 6 | Sample Point | 58 | 58 |

## Lengths and stream orders

| Column | Meaning |
|----|----|
| `link_lngth` | length of the link (m) |
| `virt_lngth` | length of the part of the link that is a virtual stream (m); 0 unless the network has virtual streams (see [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)). In `stream_points_attr`, `virtual` is 1 for a virtual stream cell |
| `USChnLn_Fr` | length of the longest channel upstream: the distance along the streams to the farthest channel head (m) |
| `USChnLn_To` | total length of all channels upstream (m) |
| `sbbsn_area` | area of the link’s subbasin (m²) |
| `link_slope` | average slope of the link |
| `cont_slope` | slope of the stream at each cell (in `stream_points_attr`) |
| `Elevation` | elevation of the cell |
| `StOrd_Str` | Strahler order: 1 for headwater links; where two links of the same order meet, the order increases by one |
| `StOrd_Hort` | Horton order: the Strahler order of the whole main stem, carried up to its head |
| `StOrd_Hack` | Hack order: 1 for the main stem, 2 for its tributaries, 3 for theirs, … |
| `StOrd_Shr` | Shreve magnitude: the number of headwater links upstream |

The four stream orders on the same area:

``` r

orders <- c(StOrd_Str = "Strahler", StOrd_Hort = "Horton", StOrd_Hack = "Hack", StOrd_Shr = "Shreve")

order_lines <- near(lines) |>
  left_join(attrs |> select(link_id, all_of(names(orders))), by = "link_id") |>
  pivot_longer(all_of(names(orders)), names_to = "order", values_to = "value") |>
  mutate(order = factor(orders[order], orders))

ggplot() +
  geom_sf(data = order_lines, aes(colour = value, linewidth = value)) +
  geom_sf_text(
    data = line_labels(order_lines, "value"),
    aes(label = label, hjust = hjust), size = 2.6, colour = "black"
  ) +
  scale_colour_gradient(low = "#9ecae1", high = "#08306b", guide = "none") +
  scale_linewidth(range = c(0.6, 2.2), guide = "none") +
  facet_wrap(~order, nrow = 2) +
  zoom_to(focal_streams, 300) +
  map_theme
```

![](network-terms_files/figure-html/unnamed-chunk-12-1.png)

Strahler and Horton orders grow downstream; Horton labels a whole main
stem with its highest order. Hack orders count the other way, from the
main stem out. The Shreve magnitude adds up the headwater links.

The two upstream channel lengths along the network, for the whole study
area:

``` r

lines |>
  left_join(attrs |> select(link_id, USChnLn_Fr, USChnLn_To), by = "link_id") |>
  pivot_longer(c(USChnLn_Fr, USChnLn_To), names_to = "column", values_to = "m") |>
  ggplot() +
  geom_sf(aes(colour = m / 1000), linewidth = 0.6) +
  scale_colour_viridis_c(trans = "log10", name = "km (log scale)") +
  facet_wrap(~column) +
  coord_sf(datum = NA) +
  map_theme +
  theme(legend.key.width = unit(1.5, "cm"))
```

![](network-terms_files/figure-html/unnamed-chunk-13-1.png)

## Sampling sites: decimal `link_id`s

Sampling points are snapped to the nearest stream (`snapped_points`),
and the link they fall on is split there. The part from the site down to
the link’s original pour point keeps the `link_id` (e.g. `98`); the part
ending at the site gets a decimal one (`98.1`). With several sites on a
link, the decimals count upstream: `98.1` ends at the lowest site,
`98.2` at the next one up, and so on. The site cells get `link_class` 6
(Sample Point), and `site_id` in `stream_links_attr` is the site at the
pour point of a decimal link.

``` r

split_ids <- attrs$link_id[grepl("\\.", attrs$link_id)]
site_link <- split_ids[1]
base_link <- sub("\\..*$", "", site_link)
family <- lines |> filter(sub("\\..*$", "", link_id) == base_link)

ggplot() +
  geom_sf(data = st_filter(lines, st_buffer(st_union(family), 400)), colour = "grey75", linewidth = 0.5) +
  geom_sf(data = family, aes(colour = link_id), linewidth = 1.8) +
  geom_sf(data = links |> filter(link_id %in% family$link_id), size = 2.6) +
  geom_sf(data = sites |> filter(link_id %in% family$link_id), shape = 21, fill = "#f2a600", size = 4) +
  geom_sf_label(data = line_labels(family, "link_id"), aes(label = label, hjust = hjust), size = 3.2, label.size = 0.2) +
  scale_colour_manual(values = pal, name = "link_id") +
  zoom_to(family, 300) +
  map_theme
```

![](network-terms_files/figure-html/unnamed-chunk-14-1.png)

The sampling site (yellow) is the pour point of the decimal link.

``` r

attrs |>
  filter(link_id %in% family$link_id) |>
  select(link_id, site_id, link_type, link_lngth, dslink_id1, any_of(us_cols)) |>
  knitr::kable()
```

| link_id | site_id | link_type     | link_lngth | dslink_id1 | uslink_id1 | uslink_id2 |
|:--------|:--------|:--------------|-----------:|-----------:|-----------:|-----------:|
| 12.3    | 41      | Sample Point  |  1003.6753 |       12.2 |         NA |         NA |
| 12.2    | 43      | Sample Point  |  2162.4978 |       12.1 |       12.3 |         NA |
| 12.1    | 44      | Sample Point  |  1483.6753 |       12.0 |       12.2 |         NA |
| 12      | NA      | Exterior Link |   506.9848 |      197.1 |       12.1 |         NA |

## Flow path tables

[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
lists, for every link, the links upstream and downstream of it, so that
catchments and flow paths are lookups rather than traces:

| Table | Columns | One row per |
|----|----|----|
| `us_flowpaths` | `pour_point_id`, `origin_link_id` | link (`pour_point_id`) and each link upstream of it, itself included (`origin_link_id`) |
| `ds_flowpaths` | `origin_link_id`, `destination_link_id` | link (`origin_link_id`) and each link downstream of it, itself included |

The catchment of a link is the union of the subbasins of its
`us_flowpaths` origins, and its flow path to the outlet is the lines of
its `ds_flowpaths` destinations:

``` r

upstream_of <- us_flow |> filter(pour_point_id == focal_id) |> pull(origin_link_id)
downstream_of <- read_ihydro(hydro_out, "ds_flowpaths") |>
  filter(origin_link_id == focal_id) |>
  pull(destination_link_id)

path_lines <- bind_rows(
  lines |> filter(link_id %in% upstream_of) |> mutate(table = "us_flowpaths: upstream"),
  lines |> filter(link_id %in% downstream_of, link_id != focal_id) |> mutate(table = "ds_flowpaths: downstream")
)

ggplot() +
  geom_sf(data = subbasins |> filter(link_id %in% upstream_of), fill = "#257de0", alpha = 0.15, colour = "white") +
  geom_sf(data = st_filter(lines, st_buffer(st_union(path_lines), 1000)), colour = "grey80", linewidth = 0.4) +
  geom_sf(data = path_lines, aes(colour = table), linewidth = 1.3) +
  geom_sf(data = links |> filter(link_id == focal_id), size = 3) +
  scale_colour_manual(values = pal[c(2, 1)], name = NULL) +
  zoom_to(path_lines, 500) +
  map_theme
```

![](network-terms_files/figure-html/unnamed-chunk-16-1.png)

In blue, the 7 links upstream of the focal link (black dot), itself
included, with their subbasins: its catchment. In orange, the 2 links
below it down to the outlet.

## Other identifiers

| Name | Where | Meaning |
|----|----|----|
| `site_id` | `snapped_points`, `original_points`, `stream_links_attr` | the site identifier, from the column named by `site_id_col` |
| `site_id_col` | table | the name of that column |
| `unn_group` | `unnest_catchment` | a group of links whose catchments do not overlap; outlet-targeted weights (iFLO, HAiFLO) are stored one group per layer (`iFLO_unn_group<id>`; see [`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md)) |
| `origin`, `destination` | `fcon_pwise_dist`, `funcon_pwise_dist` | the two links of a pair (see [`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md)) |
| `ID` | `stream_points`, `stream_points_attr` | the stream cell, joining the two |
