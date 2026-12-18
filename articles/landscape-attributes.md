# Weighting schemes and landscape attributes

Layers of interest (*loi*) are the landscape features to relate to the
responses measured in streams: land cover, geology, soils, slope, NDVI,
… Whether a feature is present in a catchment is not always enough to
predict its effect in the stream: where it lies relative to the streams,
and to areas of high flow accumulation, matters too (Peterson *et al.*
2011).

**ihydro** summarises layers of interest over catchments with the
inverse-distance weighting schemes of **hydroweight** (Kielstra *et al.*
2021). Distances are measured along the D8 flow path, and `inv()` is the
`inv_function` (by default `function(x) (x * 0.001 + 1)^-1`, with `x` in
meters: a weight of 1/2 at 1 km):

| Scheme | Weight of a cell | Emphasises |
|----|----|----|
| lumped | 1 | the whole catchment equally |
| iFLS | `inv(flow distance to the nearest stream)` | cells near any stream |
| HAiFLS | `iFLS * (flow accumulation + 1)`, stream cells excluded | near-stream cells that collect much flow |
| iFLO | `inv(flow distance to the sampling point or reach outlet)` | cells near the site |
| HAiFLO | `iFLO * (flow accumulation + 1)`, outlet cell excluded | near-site cells that collect much flow |

Distance-weighted means are `sum(w x) / sum(w)`, and distance-weighted
SDs follow
[`hydroweight::hydroweight_attributes()`](https://rdrr.io/pkg/hydroweight/man/hydroweight_attributes.html)
(see
[`?fasttrib_points`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)).
The weights equal those of **hydroweight**; its Euclidean schemes
(iEucO, iEucS) are not implemented.

This article follows the structure of the **hydroweight** tutorial: one
site first, its weight surfaces and attributes, then several sites, the
choice of inverse-distance function, the effect of the stream threshold,
and finally the whole study area.

## Setup

The network of
[`vignette("ihydro")`](https://p-schaefer.github.io/ihydro/articles/ihydro.md):

``` r

library(ihydro)
library(tmap)
library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(whitebox)

tmap_options(component.autoscale = FALSE)
future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_attributes")
dir.create(ex_loc, showWarnings = FALSE)

toy_dem <- ex_data("elev_ned_30m.tif")
terra::writeRaster(toy_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)
sites <- ex_data("sites_nc.shp")

hydro_net <- function(threshold, name) {
  process_hydrology(
    dem = toy_dem,
    output_filename = file.path(ex_loc, paste0(name, ".gpkg")),
    burn_streams = ex_data("streams.shp"),
    min_length = 10,
    threshold = threshold,
    points = sites,
    site_id_col = "site_id",
    snap_distance = 250L,
    break_on_noSnap = FALSE
  )
}

hydro_out <- hydro_net(100L, "Processed_Hydrology")

stream_lines <- read_ihydro(hydro_out, "stream_lines")
snapped_points <- read_ihydro(hydro_out, "snapped_points")
```

### Layers of interest: `process_loi()`

The example data has a land use raster, a geology polygon layer and
point sources of pollution (buffered here to 60 m polygons). We also
derive a numeric layer, slope, from the DEM.

``` r

ex_data("landuse_r.tif") |>
  setNames("LC") |>
  writeRaster(file.path(ex_loc, "LC.tif"), overwrite = TRUE)

writeVector(ex_data("geology.shp"), file.path(ex_loc, "geology.shp"), overwrite = TRUE)

ex_data("pointsources.shp") |>
  st_as_sf() |>
  mutate(pointsource = "pontsrc") |>
  st_buffer(60) |>
  write_sf(file.path(ex_loc, "pointsources.shp"))

landuse_r_path <- file.path(ex_loc, "LC.tif")
geology_path <- file.path(ex_loc, "geology.shp")
pointsources_path <- file.path(ex_loc, "pointsources.shp")

# A numeric raster
wbt_slope(
  dem = file.path(ex_loc, "toy_dem.tif"),
  output = file.path(ex_loc, "slope.tif")
)
```

[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
standardizes numeric and categorical layers: it projects and resamples
them to the DEM, and splits each categorical layer, raster or polygon,
into one raster per class.

``` r

output_filename_loi <- file.path(ex_loc, "Processed_loi.gpkg")

loi_combined <- process_loi(
  dem = toy_dem,
  num_inputs = list(
    # file paths, or any sf or terra object
    slope = file.path(ex_loc, "slope.tif")
  ),
  cat_inputs = list(
    landcover = landuse_r_path,
    geology = geology_path,
    pointsources = pointsources_path
  ),
  variable_names = list(
    # attributes to use from vector inputs; unlisted inputs are used whole
    geology = "GEO_NAME",
    pointsources = "pontsrc"
  ),
  output_filename = output_filename_loi,
  return_products = TRUE
)

ihydro_layers(loi_combined)
#>         layer_name data_type data_group
#> 1    GEO_NAME_CZam    Raster        loi
#> 2    GEO_NAME_CZbg    Raster        loi
#> 3    GEO_NAME_CZfg    Raster        loi
#> 4     GEO_NAME_CZg    Raster        loi
#> 5    GEO_NAME_CZig    Raster        loi
#> 6    GEO_NAME_CZlg    Raster        loi
#> 7    GEO_NAME_CZve    Raster        loi
#> 8      GEO_NAME_Km    Raster        loi
#> 9             LC_1    Raster        loi
#> 10            LC_2    Raster        loi
#> 11            LC_3    Raster        loi
#> 12            LC_4    Raster        loi
#> 13            LC_5    Raster        loi
#> 14            LC_6    Raster        loi
#> 15            LC_7    Raster        loi
#> 16 pontsrc_pontsrc    Raster        loi
#> 17           slope    Raster        loi
#> 18 ihydro_versions     Table       meta
#> 19        loi_meta     Table       meta
#> 20      DEM_Extent    Vector       meta
```

[`summary()`](https://rspatial.github.io/terra/reference/summary.html)
counts the layers, and
[`plot()`](https://rspatial.github.io/terra/reference/plot.html) of a
GeoPackage of layers of interest draws the first of them. Each class of
a categorical layer is now a raster, with 1 where the class is present
and `NA` elsewhere:

``` r

summary(loi_combined)
#> <ihydro> /tmp/Rtmp4jVTNl/ihydro_attributes/Processed_loi.gpkg (1.6 MB)
#> Grid
#>   Cells              500 x 450
#>   Resolution         30 x 30
#>   CRS                Lambert Conformal Conic
#> Layers of interest
#>   Numeric            1
#>   Categorical        16
```

``` r

plot(loi_combined)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-6-1.png)

The layers of interest can instead be added to the hydrology GeoPackage,
to keep everything in one file. With `input` given,
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
writes there:

``` r

hydro_out <- process_loi(
  input = hydro_out,
  num_inputs = list(slope = file.path(ex_loc, "slope.tif")),
  cat_inputs = list(
    landcover = landuse_r_path,
    geology = geology_path,
    pointsources = pointsources_path
  ),
  variable_names = list(geology = "GEO_NAME", pointsources = "pontsrc"),
  return_products = FALSE # these layers can be large; best not returned to R
)
```

## One site

### The target and its catchment

We pick a sampling site with a mid-sized catchment that covers more than
one geology class, so that all the examples below have something to
show:

``` r

acc <- read_ihydro(hydro_out, "dem_accum_d8")
site_acc <- terra::extract(acc, vect(snapped_points))[, 2]
candidates <- snapped_points$site_id[
  site_acc >= quantile(site_acc, 0.5) & site_acc <= quantile(site_acc, 0.9)
]

candidate_catchments <- get_catchment(hydro_out, sample_points = candidates) |>
  left_join(st_drop_geometry(snapped_points), by = "link_id")
geology <- read_sf(geology_path) |>
  st_transform(st_crs(candidate_catchments))

geology_mix <- st_intersection(select(candidate_catchments, site_id), select(geology, GEO_NAME))
geology_mix$area <- as.numeric(st_area(geology_mix))
geology_mix <- geology_mix |>
  st_drop_geometry() |>
  group_by(site_id) |>
  summarise(classes = sum(area / sum(area) > 0.1), largest_share = max(area / sum(area)))

site <- geology_mix |>
  arrange(desc(classes), largest_share) |>
  slice(1) |>
  pull(site_id)
site_point <- snapped_points |> filter(site_id == site)
```

Its catchment (outlined) over the conditioned DEM, with the streams and
the site (orange):

``` r


site_catchment <- get_catchment(hydro_out, sample_points = site)
site_box <- st_bbox(st_buffer(site_catchment, 300))
clip <- function(r) mask(crop(r, vect(site_catchment)), vect(site_catchment))

tm_shape(read_ihydro(hydro_out, "dem_final"), bbox = site_box) +
  tm_raster(
    col.scale = tm_scale_continuous(values = "viridis"),
    col.legend = tm_legend(title = "Elevation (m)")
  ) +
  tm_shape(stream_lines) +
  tm_lines(col = "grey80", lwd = 1) +
  tm_shape(site_catchment) +
  tm_borders(col = "#8b1a1a", lwd = 2.5) +
  tm_shape(site_point) +
  tm_dots(fill = "#f47230", size = 0.7, col = "black") +
  tm_layout(frame = FALSE, legend.outside = TRUE)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-9-1.png)

### The weight surfaces

[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
computes the weight rasters. With `return_products = TRUE` they are also
returned: iFLS and HAiFLS as one layer, and iFLO and HAiFLO as one layer
per group of non-overlapping catchments (`iFLO_unn_group<id>`). The
`unnest_catchment` table of the hydrology GeoPackage gives each site’s
group.

``` r

w_site <- prep_weights(
  input = hydro_out,
  output_filename = file.path(ex_loc, "weights_one_site.gpkg"),
  sample_points = site,
  return_products = TRUE
)

names(w_site)
#> [1] "outfile" "iFLS"    "HAiFLS"  "iFLO"    "HAiFLO"

unnest <- read_ihydro(hydro_out, "unnest_catchment")
site_group <- unnest$unn_group[unnest$link_id == site_point$link_id]
```

The five weighting schemes over the catchment. The flow-accumulation
weighted surfaces span several orders of magnitude, so they are shown on
a log scale.

``` r

w_rast <- clip(c(
  setValues(read_ihydro(hydro_out, "dem_final"), 1),
  w_site$iFLS,
  log10(w_site$HAiFLS),
  w_site$iFLO[[paste0("iFLO_unn_group", site_group)]],
  log10(w_site$HAiFLO[[paste0("HAiFLO_unn_group", site_group)]])
))
names(w_rast) <- c("lumped", "iFLS", "log10(HAiFLS)", "iFLO", "log10(HAiFLO)")

site_streams <- vect(st_intersection(stream_lines, site_catchment))

plot(
  w_rast,
  nc = 3,
  col = hcl.colors(100, "viridis"),
  axes = FALSE,
  box = FALSE,
  fun = function() {
    lines(site_streams, col = "white", lwd = 0.6)
    points(vect(site_point), pch = 21, bg = "#f47230", cex = 1.6)
  }
)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-11-1.png)

Lumped weights are 1 everywhere in the catchment. iFLS is high along
every stream; HAiFLS picks out the cells just off the streams that drain
large areas. iFLO decays with flow distance from the site; HAiFLO is
dominated by the main channel leading to it.

A group layer can hold the weights of several requested targets whose
catchments do not overlap; its other cells are `NA`. To look at one
site’s weights, mask the group layer with that site’s catchment, as
[`clip()`](https://rdrr.io/r/graphics/clip.html) does here.

### Attributes for the site

[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
summarises every layer of interest with every weighting scheme. With
`iDW_file = NULL`, the weights it needs are computed on the fly in a
temporary file; here we pass the weights computed above. A weight file
belongs to the network it was made from: when the network is rebuilt
with other settings,
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
stops with an error, and the weights have to be made again.

``` r

site_attr <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "site_wgtattr.csv"),
  loi_file = output_filename_loi,
  iDW_file = w_site,
  sample_points = site,
  weighting_scheme = c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  loi_numeric_stats = c("mean", "sd", "median", "min", "max"),
  quantiles = c(0.25, 0.75) # lumped quantiles use the catchment polygons
)

dim(site_attr)
#> [1]  1 97
```

The output has one row per site and one column per layer, scheme and
statistic, named `<layer>_<scheme>_<statistic>`. Below, the columns are
reshaped into one table per type of layer.

``` r

schemes <- c("lumped", "iFLS", "HAiFLS", "iFLO", "HAiFLO")

# Proportions of the classes of a categorical layer, one row per class
class_table <- function(attr, prefix) {
  attr |>
    select(starts_with(prefix) & ends_with("_prop")) |>
    pivot_longer(everything(), names_to = "column", values_to = "prop") |>
    mutate(
      scheme = factor(sub(".*_([^_]+)_prop$", "\\1", column), schemes),
      class = sub(paste0("^", prefix, "(.*)_[^_]+_prop$"), "\\1", column)
    ) |>
    select(class, scheme, prop) |>
    pivot_wider(names_from = scheme, values_from = prop) |>
    filter(if_any(-class, ~ .x > 0)) |> # classes present in the catchment
    mutate(across(-class, ~ round(.x, 3)))
}
pct <- function(x) scales::percent(x, 1)
```

**A numeric raster: slope.** Lumped statistics of the slope (degrees) in
the catchment, and its distance-weighted mean and SD under each scheme:

``` r

slope_site <- clip(rast(file.path(ex_loc, "slope.tif")))

tm_shape(slope_site) +
  tm_raster(
    col.scale = tm_scale_continuous(values = "brewer.yl_or_rd"),
    col.legend = tm_legend(title = "Slope (degrees)")
  ) +
  tm_shape(site_point) +
  tm_dots(fill = "#257de0", size = 0.6, col = "black") +
  tm_layout(frame = FALSE, legend.outside = TRUE)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-14-1.png)

``` r

site_attr |>
  select(starts_with("slope_lumped_")) |>
  rename_with(~ sub("slope_lumped_", "", .x)) |>
  knitr::kable(digits = 2, caption = "Lumped slope statistics")
```

| median |  q25 |  q75 | mean |   sd | min |   max |
|-------:|-----:|-----:|-----:|-----:|----:|------:|
|   2.88 | 1.81 | 4.13 | 3.14 | 1.79 |   0 | 12.28 |

Lumped slope statistics {.table}

``` r


site_attr |>
  select(matches("^slope_.*_(mean|sd)$")) |>
  pivot_longer(everything(), names_to = c("scheme", "stat"), names_pattern = "slope_(.*)_(mean|sd)") |>
  pivot_wider(names_from = stat, values_from = value) |>
  mutate(scheme = factor(scheme, schemes)) |>
  arrange(scheme) |>
  knitr::kable(digits = 2, caption = "Weighted mean and SD of slope")
```

| scheme | mean |   sd |
|:-------|-----:|-----:|
| lumped | 3.14 | 1.79 |
| iFLS   | 3.17 | 1.82 |
| HAiFLS | 3.00 | 1.71 |
| iFLO   | 3.40 | 1.91 |
| HAiFLO | 3.17 | 2.01 |

Weighted mean and SD of slope {.table}

**A categorical raster: land cover.** The land cover classes in the
catchment, and the (weighted) proportion of the catchment in each class:

``` r

lc_site <- clip(as.factor(rast(landuse_r_path)))

tm_shape(lc_site) +
  tm_raster(
    col.scale = tm_scale_categorical(values = "brewer.set2"),
    col.legend = tm_legend(title = "Land cover class")
  ) +
  tm_shape(site_point) +
  tm_dots(fill = "black", size = 0.6) +
  tm_layout(frame = FALSE, legend.outside = TRUE)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-16-1.png)

``` r

class_table(site_attr, "LC_") |>
  knitr::kable(caption = "Proportion of the catchment in each land cover class")
```

| class | lumped |  iFLS | HAiFLS |  iFLO | HAiFLO |
|:------|-------:|------:|-------:|------:|-------:|
| 1     |  0.650 | 0.649 |  0.644 | 0.596 |  0.205 |
| 3     |  0.168 | 0.168 |  0.191 | 0.201 |  0.215 |
| 4     |  0.043 | 0.042 |  0.032 | 0.043 |  0.032 |
| 5     |  0.133 | 0.135 |  0.120 | 0.154 |  0.525 |
| 6     |  0.006 | 0.007 |  0.012 | 0.007 |  0.023 |

Proportion of the catchment in each land cover class {.table}

**A polygon layer: geology.** Polygon layers are rasterised by
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md),
so they are summarised like categorical rasters:

``` r

geology_site <- st_intersection(geology, st_geometry(site_catchment))

tm_shape(geology_site) +
  tm_polygons(
    fill = "GEO_NAME",
    fill.scale = tm_scale_categorical(values = "brewer.pastel1"),
    fill.legend = tm_legend(title = "Geology")
  ) +
  tm_shape(site_point) +
  tm_dots(fill = "black", size = 0.6) +
  tm_layout(frame = FALSE, legend.outside = TRUE)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-18-1.png)

``` r

geology_table <- class_table(site_attr, "GEO_NAME_")
knitr::kable(geology_table, caption = "Proportion of the catchment in each geology class")
```

| class | lumped |  iFLS | HAiFLS |  iFLO | HAiFLO |
|:------|-------:|------:|-------:|------:|-------:|
| CZfg  |  0.335 | 0.333 |  0.344 | 0.203 |  0.071 |
| CZig  |  0.222 | 0.224 |  0.221 | 0.378 |  0.589 |
| CZlg  |  0.443 | 0.443 |  0.435 | 0.418 |  0.340 |

Proportion of the catchment in each geology class {.table}

``` r


near_site <- geology_table[which.max(geology_table$HAiFLO - geology_table$lumped), ]
```

Within each column, the proportions of a layer’s classes add up to 1. A
class that lies mostly near the streams, or near the site, gets a larger
weighted proportion than its lumped one. Here CZig covers 22% of the
catchment but carries 59% of the HAiFLO weight: it is the geology along
the channel just upstream of the site.

## Several sites

Weights for several sites at once: here three sites on the same flow
path, whose catchments are nested. Overlapping catchments cannot share a
layer, so they go into different groups, and each site’s iFLO surface is
read from its own group layer:

``` r

all_catchments <- get_catchment(hydro_out, sample_points = snapped_points$site_id) |>
  left_join(st_drop_geometry(snapped_points), by = "link_id")
upstream_sites <- st_contains(all_catchments, snapped_points)

# The smallest catchment with at least two other sites upstream, and the two
# largest of those
sites_upstream <- lapply(seq_along(upstream_sites), function(i) {
  setdiff(snapped_points$site_id[upstream_sites[[i]]], all_catchments$site_id[i])
})
outer <- all_catchments |>
  mutate(area = as.numeric(st_area(geom)), n_upstream = lengths(sites_upstream)) |>
  filter(n_upstream >= 2) |>
  slice_min(area, n = 1)
nested <- all_catchments |>
  filter(site_id %in% sites_upstream[[match(outer$site_id, all_catchments$site_id)]]) |>
  mutate(area = as.numeric(st_area(geom))) |>
  slice_max(area, n = 2)
three <- c(nested$site_id[order(st_area(nested))], outer$site_id) # upstream to downstream

w_three <- prep_weights(
  input = hydro_out,
  output_filename = file.path(ex_loc, "weights_three_sites.gpkg"),
  sample_points = three,
  weighting_scheme = "iFLO",
  return_products = TRUE
)

three_catchments <- get_catchment(hydro_out, sample_points = three) |>
  left_join(st_drop_geometry(snapped_points), by = "link_id")
three_box <- vect(st_as_sfc(st_bbox(three_catchments)))

iflo_three <- rast(lapply(three, function(s) {
  ct <- three_catchments |> filter(site_id == s)
  g <- unnest$unn_group[unnest$link_id == ct$link_id]
  r <- mask(crop(w_three$iFLO[[paste0("iFLO_unn_group", g)]], three_box), vect(ct))
  setNames(r, paste("Site", s))
}))

plot(
  iflo_three,
  nc = 3,
  col = hcl.colors(100, "viridis"),
  range = c(0, 1),
  axes = FALSE,
  box = FALSE,
  legend = FALSE,
  fun = function() {
    lines(vect(st_crop(stream_lines, st_bbox(three_catchments))), col = "grey70", lwd = 0.4)
    lines(vect(outer), col = "#8b1a1a", lwd = 1.5)
    points(vect(snapped_points |> filter(site_id %in% three)), pch = 21, bg = "#f47230", cex = 1.3)
  }
)
```

![](landscape-attributes_files/figure-html/unnamed-chunk-20-1.png)

From upstream to downstream: each site’s iFLO is 1 at its own outlet and
decays up its catchment, which is part of the catchment of the sites
below it (outlined: the downstream site’s catchment).

All sampling sites at once, with the default weights computed on the
fly:

``` r

final_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "sample_points_wgtattr.csv"),
  loi_file = output_filename_loi,
  sample_points = snapped_points$site_id,
  weighting_scheme = schemes,
  loi_numeric_stats = c("mean", "sd", "min", "max")
)

final_attributes
#> # A tibble: 60 × 94
#>    link_id site_id slope_lumped_mean slope_lumped_sd slope_lumped_min
#>    <chr>   <chr>               <dbl>           <dbl>            <dbl>
#>  1 1159.1  41                   2.38            1.57          0.00253
#>  2 1137.1  1                    2.95            1.47          0.194  
#>  3 104.1   62                   3.18            1.82          0.0667 
#>  4 1124.1  32                   2.65            1.49          0.0404 
#>  5 148.1   26                   2.83            1.35          0.152  
#>  6 1122.1  4                    3.34            1.76          0.146  
#>  7 1101.1  43                   2.90            1.67          0.00253
#>  8 177.1   63                   4.87            2.25          0.778  
#>  9 1086.1  7                    2.74            1.77          0.0323 
#> 10 1082.1  5                    2.51            1.61          0.0323 
#> # ℹ 50 more rows
#> # ℹ 89 more variables: slope_lumped_max <dbl>, LC_1_lumped_prop <dbl>,
#> #   LC_2_lumped_prop <dbl>, LC_3_lumped_prop <dbl>, LC_4_lumped_prop <dbl>,
#> #   LC_5_lumped_prop <dbl>, LC_6_lumped_prop <dbl>, LC_7_lumped_prop <dbl>,
#> #   GEO_NAME_CZfg_lumped_prop <dbl>, GEO_NAME_CZbg_lumped_prop <dbl>,
#> #   GEO_NAME_CZam_lumped_prop <dbl>, GEO_NAME_Km_lumped_prop <dbl>,
#> #   GEO_NAME_CZg_lumped_prop <dbl>, GEO_NAME_CZve_lumped_prop <dbl>, …
```

### How much does weighting change the summary?

Each weighted summary against the lumped one, across the sampling sites,
for mean slope and for the land cover class whose lumped proportion
varies most among the sites:

``` r

lc_cols <- grep("^LC_.*_lumped_prop$", names(final_attributes), value = TRUE)
lc_var <- sub("_lumped_prop$", "", lc_cols[which.max(sapply(final_attributes[lc_cols], sd, na.rm = TRUE))])

weighted_schemes <- schemes[-1]

compare_schemes <- function(attr, var, stat, label) {
  attr |>
    select(site_id, lumped = paste(var, "lumped", stat, sep = "_"), any_of(paste(var, weighted_schemes, stat, sep = "_"))) |>
    pivot_longer(-c(site_id, lumped), names_to = "scheme", values_to = "weighted") |>
    mutate(
      scheme = factor(sub(paste0("^", var, "_(.*)_", stat, "$"), "\\1", scheme), weighted_schemes),
      variable = label
    )
}

bind_rows(
  compare_schemes(final_attributes, "slope", "mean", "Mean slope (degrees)"),
  compare_schemes(final_attributes, lc_var, "prop", paste0("Proportion of land cover ", sub("LC_", "", lc_var)))
) |>
  ggplot(aes(lumped, weighted)) +
  geom_abline(colour = "grey50") +
  geom_point(colour = "#257de0", alpha = 0.7, shape = 16) +
  facet_wrap(variable ~ scheme, scales = "free", nrow = 2, labeller = label_wrap_gen(multi_line = FALSE)) +
  labs(x = "Lumped", y = "Weighted") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](landscape-attributes_files/figure-html/unnamed-chunk-22-1.png)

Points off the 1:1 line are sites where the feature is concentrated near
(above the line) or away from (below) the streams or the site. Here iFLS
and iFLO values stay close to the lumped ones. The flow-accumulation
weighted schemes depart the most, HAiFLO in particular, as its weight is
concentrated on the channel just upstream of the site.

## Choosing the inverse-distance function

`inv_function` sets how fast the weights decay with flow distance. Six
forms, as in the **hydroweight** tutorial, with `d` the distance in km:

``` r

inv_functions <- list(
  `(d + 1)^-1 (default)` = function(x) (x * 0.001 + 1)^-1,
  `(2d + 1)^-1` = function(x) (2 * x * 0.001 + 1)^-1,
  `(d + 1)^-2` = function(x) (x * 0.001 + 1)^-2,
  `exp(-2d)` = function(x) exp(-2 * x * 0.001),
  `(d + 1)^-0.5` = function(x) (x * 0.001 + 1)^-0.5,
  `1 / log(d + 2)` = function(x) 1 / log(x * 0.001 + 2)
)

curves <- bind_rows(lapply(names(inv_functions), function(f) {
  d <- seq(0, 10000, by = 50)
  tibble(fun = f, km = d / 1000, weight = inv_functions[[f]](d))
})) |>
  mutate(fun = factor(fun, names(inv_functions)))

ggplot(curves, aes(km, weight)) +
  geom_line(colour = "#257de0", linewidth = 1) +
  facet_wrap(~fun, scales = "free_y", nrow = 2) +
  labs(x = "Flow distance (km)", y = "Weight") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](landscape-attributes_files/figure-html/unnamed-chunk-23-1.png)

Functions that decay fast (`exp(-2d)`, `(d + 1)^-2`) concentrate the
weight on the cells nearest the target; those that decay slowly
(`(d + 1)^-0.5`, `1 / log(d + 2)`) spread it across the catchment,
towards the lumped value. The iFLO-weighted mean slope of every site
with a slow, the default, and a fast function:

``` r

inv_compare <- c("(d + 1)^-0.5", "(d + 1)^-1 (default)", "exp(-2d)")

iflo_by_fun <- bind_rows(lapply(inv_compare, function(f) {
  fasttrib_points(
    input = hydro_out,
    out_filename = file.path(ex_loc, paste0("inv_", match(f, inv_compare), ".csv")),
    loi_file = output_filename_loi,
    loi_cols = "slope",
    sample_points = snapped_points$site_id,
    weighting_scheme = c("lumped", "iFLO"),
    loi_numeric_stats = "mean",
    inv_function = inv_functions[[f]]
  ) |>
    mutate(fun = f)
})) |>
  mutate(fun = factor(fun, inv_compare))

ggplot(iflo_by_fun, aes(slope_lumped_mean, slope_iFLO_mean)) +
  geom_abline(colour = "grey50") +
  geom_point(colour = "#257de0", alpha = 0.7, shape = 16) +
  facet_wrap(~fun) +
  labs(x = "Lumped mean slope (degrees)", y = "iFLO-weighted mean slope") +
  coord_equal() +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](landscape-attributes_files/figure-html/unnamed-chunk-24-1.png)

The mean absolute difference from the lumped value grows from 0.07
degrees with the slow function to 0.14 with the default and 0.47 with
the fast one. The weights
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
saves are computed with one `inv_function`, so compare functions with
`iDW_file = NULL`, or with a weight file for each.

## The stream threshold

iFLS and HAiFLS are measured from the nearest stream, so they depend on
how far up the valleys the network reaches: the `threshold` of the
stream extraction. Lumped, iFLO and HAiFLO depend only on the catchment.
We rebuild the network at four thresholds and summarise slope for the
sites:

``` r

thresholds <- c(100L, 300L, 1000L, 3000L)
nets <- c(list(hydro_out), lapply(thresholds[-1], function(t) hydro_net(t, paste0("threshold_", t))))

by_threshold <- bind_rows(lapply(seq_along(thresholds), function(i) {
  fasttrib_points(
    input = nets[[i]],
    out_filename = file.path(ex_loc, paste0("threshold_", thresholds[i], ".csv")),
    loi_file = output_filename_loi,
    loi_cols = "slope",
    sample_points = read_ihydro(nets[[i]], "snapped_points")$site_id,
    weighting_scheme = schemes,
    loi_numeric_stats = "mean"
  ) |>
    mutate(threshold = thresholds[i])
}))
```

A site can snap to a different stream as the network thins out, which
changes its whole catchment. To compare like with like, we keep the
sites that are on the network at every threshold with the same
catchment, judged by their lumped mean slope:

``` r

same_catchment <- by_threshold |>
  group_by(site_id) |>
  filter(n() == length(thresholds), diff(range(slope_lumped_mean)) < 1e-6) |>
  ungroup()

same_catchment |>
  select(site_id, threshold, ends_with("_mean")) |>
  pivot_longer(ends_with("_mean"), names_to = "scheme", values_to = "slope") |>
  mutate(scheme = factor(sub("slope_(.*)_mean", "\\1", scheme), schemes)) |>
  ggplot(aes(threshold, slope, group = site_id)) +
  geom_line(colour = "#257de0", alpha = 0.5) +
  geom_point(colour = "#257de0", size = 1.2) +
  scale_x_log10(breaks = thresholds) +
  facet_wrap(~scheme, nrow = 1) +
  labs(x = "Stream threshold (cells)", y = "Weighted mean slope (degrees)") +
  theme_bw() +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1))
```

![](landscape-attributes_files/figure-html/unnamed-chunk-27-1.png)

18 sites keep the same catchment at every threshold. Each line is one of
them. Lumped, iFLO and HAiFLO are flat, as they should be; iFLS and
HAiFLS change as streams are added or removed near the cells of the
catchment. Choose the threshold for stream-targeted schemes with the
same care as the schemes themselves.

## Across the whole study area

To predict across the landscape, attributes are needed for every reach.
Leaving both `sample_points` and `link_id` as `NULL` gives all reaches;
iFLO and HAiFLO are then weighted by the flow distance to each reach’s
own outlet.

Here the weighting layers are first saved with
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md),
so they can be reused by later
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
calls (e.g. with other layers of interest). They can be large, so
consider whether they need to be kept.

``` r

dw_time <- system.time(
  Processed_HW <- prep_weights(
    input = hydro_out,
    output_filename = file.path(ex_loc, "Processed_HW_out.gpkg"),
    weighting_scheme = c("iFLS", "iFLO", "HAiFLO", "HAiFLS")
  )
)

fasttrib_points_time <- system.time(
  final_attributes_all <- fasttrib_points(
    input = hydro_out,
    out_filename = file.path(ex_loc, "all_reaches_wgtattr.csv"),
    loi_file = output_filename_loi,
    iDW_file = Processed_HW, # the weights calculated above
    sample_points = NULL, # neither sample_points nor link_id:
    link_id = NULL, #        all reaches
    weighting_scheme = schemes,
    loi_numeric_stats = c("mean", "sd", "min", "max")
  )
)

paste0(
  "prep_weights() took ", round(dw_time[3] / 60, 2), " minutes with ",
  future::nbrOfWorkers(), " workers."
)
#> [1] "prep_weights() took 5.18 minutes with 4 workers."

paste0(
  "fasttrib_points() took ", round(fasttrib_points_time[3] / 60, 2),
  " minutes to calculate ", ncol(final_attributes_all) - 1, " attributes across ",
  nrow(final_attributes_all), " reaches with ", future::nbrOfWorkers(), " workers."
)
#> [1] "fasttrib_points() took 0.34 minutes to calculate 93 attributes across 1301 reaches with 4 workers."
```

The proportion of the same land cover class in the catchment of every
reach, lumped and HAiFLO-weighted:

``` r

stream_lines |>
  left_join(
    final_attributes_all |>
      select(link_id, lumped = paste0(lc_var, "_lumped_prop"), HAiFLO = paste0(lc_var, "_HAiFLO_prop")),
    by = "link_id"
  ) |>
  tm_shape() +
  tm_lines(
    col = c("lumped", "HAiFLO"),
    col.scale = tm_scale_continuous(values = "brewer.yl_gn_bu", limits = c(0, 1)),
    col.free = FALSE,
    col.legend = tm_legend(title = paste("Proportion of", sub("LC_", "land cover ", lc_var))),
    lwd = 1.5
  ) +
  tm_facets(ncol = 2) +
  tm_layout(frame = FALSE, legend.outside = TRUE, legend.outside.position = "bottom")
```

![](landscape-attributes_files/figure-html/unnamed-chunk-29-1.png)

These attributes feed directly into models; see the *Modelling* article
on the package website and
[`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md).

## References

Kielstra, B., Mackereth, R., Melles, S., & Emilson E. (2021).
hydroweight: Inverse distance-weighted rasters and landscape attributes
(v1.0.0). Zenodo. <https://doi.org/10.5281/zenodo.4728559>

Peterson, E. E., Sheldon, F., Darnell, R., Bunn, S. E., & Harch, B. D.
(2011). A comparison of spatially explicit landscape representation
methods and their relationship to stream condition. Freshwater Biology,
56(3), 590–610. <https://doi.org/10.1111/j.1365-2427.2010.02507.x>
