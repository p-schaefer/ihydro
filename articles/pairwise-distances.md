# Pairwise distances and spatial autocorrelation

Because water flows one way, spatial autocorrelation in streams is
asymmetric: sites tend to be more alike when they are flow connected
(one is downstream of the other) than when they are not. **ihydro**
describes the relationships between reaches and sites with tables of
in-stream distances and proportions of shared catchment. For a more
complete treatment of spatial autocorrelation in stream networks, see
Zimmerman and Ver Hoef (2017).

## Setup

We build the same network as in
[`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md),
in one call. `pwise_dist = TRUE` computes the pairwise distances along
with the flow paths, and `pwise_all_links = TRUE` adds the
flow-unconnected pairs.

``` r

library(ihydro)
library(tmap)
library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)

tmap_options(component.autoscale = FALSE)
future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_pdist")
dir.create(ex_loc, showWarnings = FALSE)

sites <- ex_data("sites_nc.shp")

hydro_out <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(ex_loc, "Processed_Hydrology.gpkg"),
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  burn_slope_dist = 500,
  burn_slope_depth = 5,
  min_length = 10,
  depression_corr = "breach",
  threshold = 100L,
  points = sites,
  site_id_col = "site_id",
  snap_distance = 250L,
  break_on_noSnap = FALSE,
  pwise_dist = TRUE,
  pwise_all_links = TRUE,
  return_products = TRUE
)

stream_lines <- read_ihydro(hydro_out, "stream_lines")
stream_links <- read_ihydro(hydro_out, "stream_links")
snapped_points <- read_ihydro(hydro_out, "snapped_points")
```

If pairwise distances were not requested in
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
or
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md),
they can be added at any time with
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md):

``` r

hydro_out <- generate_pdist(
  input = hydro_out,
  pwise_all_links = TRUE # all link pairs; can be very slow for dense networks
)
```

## What is measured

Distances are point-to-point in-stream lengths. Each link is represented
by a single point, set with `position` (`pwise_position` in
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
and
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)):

- `"site_outlet"` (default): links that end at a sampling point (those
  with a decimal `link_id`, e.g. `10.1`) are measured from the sampling
  point, all other links from their midpoint. Distances between sampling
  points are then exact, as in SSN models.
- `"midpoint"`: every link from half way along it.
- `"outlet"`: every link from its outlet (pour point).

The two tables:

- **Flow-connected pairs** (`fcon_pwise_dist`): `directed_path_length`
  is the in-stream length from the origin’s point down to the
  destination’s point (the origin is upstream). `undirected_path_length`
  is the same value. A link with itself is 0 apart.
- **Flow-unconnected pairs** (`funcon_pwise_dist`, only with
  `pwise_all_links = TRUE`): `undirected_path_length` is `a + b`, where
  `a` and `b` are the in-stream lengths from each link’s point down to
  the confluence where their branches meet. The link below that
  confluence is not part of the distance. `directed_path_length` is 0.

Both tables also hold `prop_shared_catchment`: for a flow-connected
pair, the catchment area of the (upstream) origin as a proportion of the
catchment area of the (downstream) destination, i.e. the share of the
destination’s catchment that it shares with the origin.
`prop_shared_logcatchment` is the same ratio with log-areas. Both are 1
for a link with itself and 0 for flow-unconnected pairs.

For example, if link A flows through link X to a confluence with link B,
A and B are `len(A)/2 + len(X) + len(B)/2` apart with midpoints, and
`len(X)` apart with outlets, or by default when A and B end at sampling
points.

The points each `position` uses, around one sampling site. The link the
site sits on is split there (`link_id` with a decimal); `"site_outlet"`
uses the site for that link and midpoints for the others.

``` r

site <- snapped_points |> filter(site_id == "62")
box <- st_bbox(st_buffer(site, 700))

near_lines <- stream_lines |>
  st_filter(st_as_sfc(box)) |>
  select(link_id)

midpoints <- near_lines |>
  mutate(geom = st_line_sample(geom, sample = 0.5)) |>
  st_cast("POINT")
outlets <- stream_links |> filter(link_id %in% near_lines$link_id)

position_points <- bind_rows(
  midpoints |> mutate(position = "midpoint"),
  outlets |> select(link_id) |> mutate(position = "outlet"),
  midpoints |>
    filter(!grepl("\\.", link_id)) |>
    bind_rows(outlets |> filter(grepl("\\.", link_id)) |> select(link_id)) |>
    mutate(position = "site_outlet (default)")
)

ggplot() +
  geom_sf(data = near_lines, colour = "grey55", linewidth = 0.8) +
  geom_sf(data = position_points, aes(fill = position), shape = 21, size = 3, stroke = 0.4) +
  geom_sf(data = site, shape = 4, size = 5, stroke = 1.2) +
  scale_fill_manual(values = c("#257de0", "#f47230", "#00b894"), guide = "none") +
  facet_wrap(~position) +
  coord_sf(xlim = box[c(1, 3)], ylim = box[c(2, 4)], datum = NA, expand = FALSE) +
  theme_void() +
  theme(strip.text = element_text(size = 11, margin = margin(b = 4)))
```

![](pairwise-distances_files/figure-html/unnamed-chunk-4-1.png)

The cross marks the sampling site. Distances from ihydro 0.1.1 and
earlier were whole-link sums that also counted the link below the
confluence twice for flow-unconnected pairs, so they are not comparable.

## Reading the tables

``` r

pwise_dist <- bind_rows(
  read_ihydro(hydro_out, "fcon_pwise_dist") |> mutate(dist_type = "Flow Connected"),
  read_ihydro(hydro_out, "funcon_pwise_dist") |> mutate(dist_type = "Flow Unconnected")
)

head(pwise_dist)
#> # A tibble: 6 × 7
#>   origin destination directed_path_length prop_shared_catchment
#>   <chr>  <chr>                      <dbl>                 <dbl>
#> 1 1      1                             0                 1     
#> 2 10     10                            0                 1     
#> 3 10     1180                        190.                0.0886
#> 4 10     1197                        341.                0.0831
#> 5 10     1196                        413.                0.0764
#> 6 100    100                           0                 1     
#> # ℹ 3 more variables: prop_shared_logcatchment <dbl>,
#> #   undirected_path_length <dbl>, dist_type <chr>
```

In-stream distances from link `200` to every flow-connected link (top),
and to every flow-unconnected link (bottom):

``` r

dist_map <- function(type, col, title) {
  stream_lines |>
    left_join(
      pwise_dist |> filter(dist_type == type, origin == "200"),
      by = c("link_id" = "destination"),
      multiple = "all"
    ) |>
    tm_shape() +
    tm_lines(
      col = col,
      col.scale = tm_scale_continuous(values = "viridis", value.na = "grey85"),
      col.legend = tm_legend(title = "Distance (m)"),
      lwd = 2
    ) +
    tm_shape(stream_links |> filter(link_id == "200")) +
    tm_dots(size = 0.45, col = "black", lwd = 1) +
    tm_title(title) +
    tm_layout(legend.outside = TRUE, frame = FALSE)
}

tmap_arrange(
  dist_map("Flow Connected", "directed_path_length", "Flow-connected distance from link 200"),
  dist_map("Flow Unconnected", "undirected_path_length", "Flow-unconnected distance from link 200"),
  ncol = 1
)
```

![](pairwise-distances_files/figure-html/unnamed-chunk-6-1.png)

Link `200` is a small headwater, so it is only a sliver of the catchment
of any link below it. The proportion of shared catchment is better seen
from a sampling site with a larger catchment: here, the site whose
shares with the links downstream of it span the widest range.

``` r

fcon_sites <- pwise_dist |>
  filter(dist_type == "Flow Connected", origin %in% snapped_points$link_id, origin != destination)

origin_link <- fcon_sites |>
  group_by(origin) |>
  filter(n() >= 10) |>
  summarise(range = diff(range(prop_shared_catchment))) |>
  slice_max(range, n = 1) |>
  pull(origin)

stream_lines |>
  left_join(fcon_sites |> filter(origin == origin_link), by = c("link_id" = "destination")) |>
  tm_shape() +
  tm_lines(
    col = "prop_shared_catchment",
    col.scale = tm_scale_continuous_log10(
      values = "viridis", value.na = "grey85",
      ticks = c(0.01, 0.03, 0.1, 0.3, 1), labels = c("1%", "3%", "10%", "30%", "100%")
    ),
    col.legend = tm_legend(title = "Share of catchment\nshared with the site\n(log scale)"),
    lwd = 2.5
  ) +
  tm_shape(snapped_points |> filter(link_id == origin_link)) +
  tm_dots(size = 0.5, fill = "#f47230", col = "black") +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](pairwise-distances_files/figure-html/unnamed-chunk-7-1.png)

The share drops in steps where tributaries join, even where the
in-stream distance is small: this is what makes it a useful measure of
flow-connected autocorrelation.

## Does `position` matter?

For links that end at a sampling point, `"site_outlet"` and `"outlet"`
agree. `"midpoint"` measures from half way along each link instead,
which shifts every distance by half the link lengths at either end. Here
we compute the distances with `position = "midpoint"` on a copy of the
GeoPackage, and compare them for all pairs of sampling sites:

``` r

mid_file <- file.path(ex_loc, "midpoint.gpkg")
file.copy(hydro_out$outfile, mid_file, overwrite = TRUE)
#> [1] TRUE
hydro_mid <- generate_pdist(as_ihydro(mid_file), position = "midpoint", pwise_all_links = TRUE)

site_links <- snapped_points$link_id

site_pairs <- function(x) {
  bind_rows(
    read_ihydro(x, "fcon_pwise_dist") |> mutate(dist_type = "Flow connected"),
    read_ihydro(x, "funcon_pwise_dist") |> mutate(dist_type = "Flow unconnected")
  ) |>
    filter(origin %in% site_links, destination %in% site_links, origin != destination) |>
    select(origin, destination, dist_type, undirected_path_length)
}

position_pairs <- site_pairs(hydro_out) |>
  inner_join(
    site_pairs(hydro_mid),
    by = c("origin", "destination", "dist_type"),
    suffix = c("_site", "_mid")
  ) |>
  mutate(diff = abs(undirected_path_length_mid - undirected_path_length_site))

position_pairs |>
  ggplot(aes(undirected_path_length_site / 1000, undirected_path_length_mid / 1000)) +
  geom_abline(colour = "grey50") +
  geom_point(colour = "#257de0", alpha = 0.5, size = 1.6, shape = 16) +
  facet_wrap(~dist_type) +
  labs(
    x = "Distance between sites, position = \"site_outlet\" (km)",
    y = "position = \"midpoint\" (km)"
  ) +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](pairwise-distances_files/figure-html/unnamed-chunk-8-1.png)

Here the two agree closely: the median difference is 287 m and the
largest 1095 m, against a median distance between sites of 7.4 km. The
choice matters most for nearby sites on long links, where half a link
length is a large share of the distance between them.

## Distance matrices among sites

[`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md)
turns the long tables into square matrices between reaches: by default,
those with a sampling point. It returns one matrix for each stream
network, named after the outlet of the network. Sites of different
networks do not drain to a common outlet on the DEM, so there is no
distance along the streams between them, and they are never in one
matrix (spatial stream network models keep their distance matrices by
network for the same reason).

``` r

site_dist <- pairwise_matrix(hydro_out)

# the number of sites in each network
sapply(site_dist, nrow)
#> 971 644 
#>  45  15

round(site_dist[[1]][1:5, 1:5])
#>        1103.1 1088.1 103.1 140.1 1072.1
#> 1103.1      0  22962 14992 19646  16842
#> 1088.1  22962      0 12655  6194  12258
#> 103.1   14992  12655     0  9339   6535
#> 140.1   19646   6194  9339     0   8941
#> 1072.1  16842  12258  6535  8941      0
```

The distance is along the streams, whether one site is upstream of the
other or they are on branches that meet downstream. Other measures are
chosen with `measure`: `"flow_connected"` (the same distance, but `NA`
between sites on different branches), `"euclidean"` (in a straight
line), `"shared_catchment"` (1 minus the proportion of catchment two
sites share, which is 1 on different branches) and `"tail_up"` (shared
catchment and distance together, as in the tail-up models of
[`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md)).
All of them are 0 for a site with itself, and larger for sites that are
less alike.

``` r

# one site, and some of the sites up- or downstream of it
flow_connected <- pairwise_matrix(hydro_out, measure = "flow_connected")[[1]]
along_the_flow <- head(which(!is.na(flow_connected[1, ])), 5)
round(flow_connected[along_the_flow, along_the_flow])
#>        1103.1 1078.1 1062.1 1039.1
#> 1103.1      0   2277   3611   9486
#> 1078.1   2277      0   1334   7208
#> 1062.1   3611   1334      0   5875
#> 1039.1   9486   7208   5875      0

shared <- pairwise_matrix(hydro_out, measure = "shared_catchment")[[1]]
round(shared[along_the_flow, along_the_flow], 2)
#>        1103.1 1078.1 1062.1 1039.1
#> 1103.1   0.00   0.69   0.78   0.98
#> 1078.1   0.69   0.00   0.27   0.94
#> 1062.1   0.78   0.27   0.00   0.92
#> 1039.1   0.98   0.94   0.92   0.00
```

To work with all sites at once, the matrices have to be put in one, and
what goes between the networks is your decision:
[`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md)
has no default for it. `Inf` says “never neighbours”; methods that need
finite numbers, such as hierarchical clustering, can be given a number
larger than any distance within a network. Here sites of different
networks are put twice as far apart as the two most distant sites of a
network:

``` r

far_apart <- 2 * max(unlist(site_dist))
all_sites <- combine_networks(site_dist, between = far_apart)

heatmap(all_sites, symm = TRUE)
```

![](pairwise-distances_files/figure-html/unnamed-chunk-11-1.png)

Clusters of this matrix are groups of neighbouring sites, with
potentially high spatial autocorrelation within them. Kept together in
the folds of a cross-validation (e.g. with
[`rsample::group_vfold_cv()`](https://rsample.tidymodels.org/reference/group_vfold_cv.html)),
they show how a model predicts away from the sites it was trained on.
Because the networks are further apart than anything within them, no
group spans two networks:

``` r

groups <- all_sites |>
  as.dist() |>
  hclust() |>
  cutree(k = 5)

point_groups <- snapped_points |>
  inner_join(tibble::enframe(groups, "link_id", "group"), by = "link_id") |>
  mutate(group = factor(group))

tm_shape(read_ihydro(hydro_out, "Subbasins_poly")) +
  tm_polygons(fill = "white", col_alpha = 0.3) +
  tm_shape(stream_lines) +
  tm_lines(col = "#1f5f8b", lwd = 1) +
  tm_shape(point_groups) +
  tm_dots(
    fill = "group",
    fill.scale = tm_scale_categorical(values = "hcl.dark2"),
    fill.legend = tm_legend(title = "Group"),
    size = 0.75
  ) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](pairwise-distances_files/figure-html/unnamed-chunk-12-1.png)

## Distance and similarity of responses

Finally, pairwise differences in the response measured at the sites (the
`value` column of the example sites), against in-stream distance and
against the share of catchment. If sites close together on the network
are alike, the differences grow with distance and shrink as the shared
catchment grows.

``` r

response_table <- sites |>
  st_as_sf() |>
  as_tibble() |>
  select(site_id, value) |>
  mutate(site_id = as.character(site_id)) |>
  inner_join(snapped_points |> as_tibble() |> select(site_id, link_id), by = "site_id")

pair_diffs <- pwise_dist |>
  filter(origin %in% site_links & destination %in% site_links, origin != destination) |>
  left_join(response_table |> select(link_id, origin_value = value), by = c("origin" = "link_id")) |>
  left_join(response_table |> select(link_id, destination_value = value), by = c("destination" = "link_id")) |>
  mutate(value_diff = abs(origin_value - destination_value)) |>
  select(-origin_value, -destination_value) |>
  pivot_longer(
    c(directed_path_length, undirected_path_length, prop_shared_catchment, prop_shared_logcatchment),
    names_to = "measure",
    values_to = "dist"
  ) |>
  filter(!is.na(dist)) |>
  distinct()

pair_diffs |>
  filter(
    (measure == "directed_path_length" & dist_type == "Flow Connected") |
      (measure == "undirected_path_length" & dist_type == "Flow Unconnected"),
    dist > 0
  ) |>
  ggplot(aes(x = dist, y = value_diff)) +
  geom_point(colour = "#257de0", alpha = 0.5, shape = 16) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, colour = "black") +
  scale_x_log10(labels = scales::comma) +
  facet_wrap(~dist_type) +
  labs(x = "Pairwise in-stream distance (m)", y = "Pairwise difference in value") +
  theme_bw()
```

![](pairwise-distances_files/figure-html/unnamed-chunk-13-1.png)

Here the difference between flow-connected sites grows with the distance
between them, while between flow-unconnected sites it barely changes:
the autocorrelation in this example follows the flow. Against the share
of catchment (flow-connected pairs only):

``` r

pair_diffs |>
  filter(
    measure %in% c("prop_shared_catchment", "prop_shared_logcatchment"),
    dist_type == "Flow Connected",
    dist > 0
  ) |>
  mutate(measure = recode(
    measure,
    prop_shared_catchment = "Shared catchment",
    prop_shared_logcatchment = "Shared log-catchment"
  )) |>
  ggplot(aes(x = dist, y = value_diff)) +
  geom_point(colour = "#257de0", alpha = 0.5, shape = 16) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"), se = FALSE, colour = "black") +
  scale_x_continuous(labels = scales::percent) +
  facet_wrap(~measure, scales = "free_x") +
  labs(x = "Share of the downstream site's catchment", y = "Pairwise difference in value") +
  theme_bw()
```

![](pairwise-distances_files/figure-html/unnamed-chunk-14-1.png)

## An autocovariate: the response at nearby sites, as a predictor

If nearby sites are alike, what was measured near a reach says something
about the reach.
[`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
puts that in one number per reach: the mean of the response at the
*other* sites, weighted by a kernel that falls with their distance
(Augustin et al. 1996). A model can use it as a predictor to account for
spatial autocorrelation.

Three arguments say which sites are neighbours, and how far away they
are: `distance` (along the streams, or `"euclidean"` for a straight
line), `flow_connected` (only sites that water flows to or from), and
`direction` (only the sites upstream, or downstream). Here with an
exponential kernel whose weights fall to 37% at 2 km:

``` r

neighbour_sets <- list(
  "All in-stream neighbours" = list(),
  "Flow-connected" = list(flow_connected = TRUE),
  "Upstream" = list(direction = "upstream"),
  "Downstream" = list(direction = "downstream"),
  "Straight line" = list(distance = "euclidean")
)

nearby <- lapply(neighbour_sets, function(neighbours) {
  do.call(
    autocovariate,
    c(list(hydro_out, data = response_table, response = "value", range = 2000), neighbours)
  )
}) |>
  bind_rows(.id = "neighbours") |>
  mutate(neighbours = factor(neighbours, names(neighbour_sets)))

nearby
#> # A tibble: 300 × 6
#>    neighbours        link_id site_id autocovariate n_neighbours neighbour_weight
#>    <fct>             <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 All in-stream ne… 1103.1  41               5.56           44            0.815
#>  2 All in-stream ne… 1088.1  1                2.67           44            1.98 
#>  3 All in-stream ne… 103.1   62               4.60           44            2.79 
#>  4 All in-stream ne… 140.1   26               4.19           44            2.18 
#>  5 All in-stream ne… 1072.1  32               4.34           44            2.05 
#>  6 All in-stream ne… 1073.1  4                2.44           44            3.40 
#>  7 All in-stream ne… 1078.1  43               6.06           44            1.87 
#>  8 All in-stream ne… 176.1   63               4.55           44            4.17 
#>  9 All in-stream ne… 1036.1  7                2.43           44            3.42 
#> 10 All in-stream ne… 1037.1  5                2.53           44            2.57 
#> # ℹ 290 more rows
```

`autocovariate` is the weighted mean, `n_neighbours` the number of sites
behind it, and `neighbour_weight` their total weight: how much
information there is near the site. A site’s own value is never used,
and a site with nothing near it gets the mean of all sites
(`attr(nearby, "prior")`), towards which every value is shrunk with the
weight of one observation. A site without sites upstream of it therefore
sits at that mean in the upstream panel below.

``` r

nearby |>
  left_join(response_table |> select(link_id, value), by = "link_id") |>
  ggplot(aes(x = autocovariate, y = value)) +
  geom_point(aes(size = neighbour_weight), colour = "#257de0", alpha = 0.6, shape = 16) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.6) +
  scale_size_area(max_size = 4, name = "Weight of the\nneighbours") +
  facet_wrap(~neighbours) +
  labs(x = "Autocovariate: the value at neighbouring sites", y = "Value at the site") +
  theme_bw() +
  theme(legend.position = "inside", legend.position.inside = c(0.85, 0.22))
```

![](pairwise-distances_files/figure-html/unnamed-chunk-16-1.png)

How closely each autocovariate follows the values measured at the sites:

``` r

nearby |>
  left_join(response_table |> select(link_id, value), by = "link_id") |>
  group_by(neighbours) |>
  summarise(
    `sites with neighbours` = sum(n_neighbours > 0),
    `correlation with the site's value` = round(cor(autocovariate, value), 2)
  ) |>
  knitr::kable()
```

| neighbours | sites with neighbours | correlation with the site’s value |
|:---|---:|---:|
| All in-stream neighbours | 60 | 0.22 |
| Flow-connected | 58 | 0.39 |
| Upstream | 26 | 0.29 |
| Downstream | 56 | 0.30 |
| Straight line | 60 | 0.12 |

In this example the flow-connected neighbours say the most about a site,
and the neighbours in a straight line the least. That agrees with the
differences between pairs of sites above: the autocorrelation follows
the flow. Fewer than half of the sites have another site upstream of
them, so the upstream autocovariate carries information for those sites
only.

The autocovariate can be computed for any reach, sampled or not, which
is what a model needs to predict across the network. For the reaches
without a sampling point, the distances from every reach are needed
(`pwise_all_links = TRUE`, as here). On the map, the colour of a reach
is the value at the sites that water flows to or from, and its width is
the weight of those sites: thin reaches have no site near them, and are
close to the overall mean.

``` r

reach_autocov <- autocovariate(
  hydro_out,
  data = response_table,
  response = "value",
  range = 2000,
  flow_connected = TRUE,
  link_id = unique(stream_lines$link_id)
)

value_scale <- tm_scale_continuous(values = "viridis", limits = c(0, 10))

tm_shape(stream_lines |> left_join(reach_autocov |> select(-site_id), by = "link_id")) +
  tm_lines(
    col = "autocovariate",
    col.scale = value_scale,
    col.legend = tm_legend(title = "Value: nearby (lines),\nmeasured (points)"),
    lwd = "neighbour_weight",
    lwd.scale = tm_scale_continuous(values.scale = 4),
    lwd.legend = tm_legend(title = "Weight of the\nneighbours")
  ) +
  tm_shape(snapped_points |> inner_join(response_table |> select(site_id, value), by = "site_id")) +
  tm_dots(fill = "value", fill.scale = value_scale, fill.legend = tm_legend_hide(), size = 0.6) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](pairwise-distances_files/figure-html/unnamed-chunk-18-1.png)

An autocovariate is made from the response, so it must not see the
observations a model is tested on. Give `data` only the training sites,
and name the reaches to compute it for: the held-out sites then get a
value from the training sites, and their own response is never read.

``` r

set.seed(1)
training <- response_table |> slice_sample(n = 40)
held_out <- response_table |> anti_join(training, by = "site_id")

autocovariate(
  hydro_out,
  data = training,
  response = "value",
  range = 2000,
  sample_points = held_out$site_id
)
#> # A tibble: 20 × 5
#>    link_id site_id autocovariate n_neighbours neighbour_weight
#>    <chr>   <chr>           <dbl>        <int>            <dbl>
#>  1 140.1   26               4.36           31            1.83 
#>  2 1073.1  4                2.53           31            2.52 
#>  3 176.1   63               4.51           31            2.93 
#>  4 1059.1  8                2.75           31            2.49 
#>  5 1042.1  34               3.89           31            2.72 
#>  6 1062.1  44               5.87           31            2.21 
#>  7 1023.1  40               4.16           31            3.47 
#>  8 1024.1  18               4.30           31            4.11 
#>  9 1012.1  37               4.18           31            4.30 
#> 10 988.1   20               5.16           31            4.05 
#> 11 236.1   23               5.29           31            3.47 
#> 12 965.1   24               4.72           31            3.13 
#> 13 268.1   31               5.45           31            3.74 
#> 14 314.1   59               4.74           31            2.19 
#> 15 860.1   74               3.81            9            0.916
#> 16 820.1   78               4.56            9            0.569
#> 17 431.1   84               3.68            9            1.40 
#> 18 780.1   77               4.60            9            0.800
#> 19 500.1   76               4.47            9            1.29 
#> 20 748.1   85               4.02            9            0.635
```

In cross-validation this has to be repeated in every fold.
[`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
does that inside a tidymodels recipe, and the article [Predictive
modelling with random
forests](https://p-schaefer.github.io/ihydro/articles/modelling.html)
uses it. An autocovariate can take over part of the effect of predictors
that are spatially structured themselves (Dormann et al. 2007); spatial
stream network models
([`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md))
estimate the spatial covariance instead.

## References

Augustin, N. H., Mugglestone, M. A., & Buckland, S. T. (1996). An
autologistic model for the spatial distribution of wildlife. Journal of
Applied Ecology, 33(2), 339–347.

Dormann, C. F., McPherson, J. M., Araújo, M. B., et al. (2007). Methods
to account for spatial autocorrelation in the analysis of species
distributional data: a review. Ecography, 30(5), 609–628.

Zimmerman, D. L., & Ver Hoef, J. M. (2017). The Torgegram for fluvial
variography: characterizing spatial dependence on stream networks.
Journal of Computational and Graphical Statistics, 26(2), 253–264.
<https://doi.org/10.1080/10618600.2016.1247006>
