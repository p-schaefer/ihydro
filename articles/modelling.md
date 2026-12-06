# Predictive modelling with random forests

This article builds and validates a predictive model from the products
of **ihydro**: a random forest with spatial cross-validation (through
[tidymodels](https://www.tidymodels.org/)), predicted across the whole
stream network and explained with
[DALEX](https://github.com/ModelOriented/DALEX). Spatial autocorrelation
enters as predictors (autocovariates: what was measured at the
neighbouring sites, upstream and downstream) and through the
cross-validation folds (in-stream distances).

It uses several packages that **ihydro** does not depend on:

``` r

install.packages(c("tidymodels", "ranger", "doParallel", "DALEX", "cowplot"))
```

## Setup

The inputs are those built in
[`vignette("ihydro")`](https://p-schaefer.github.io/ihydro/articles/ihydro.md):
the stream network with sampling sites and pairwise distances, the
layers of interest, and attributes for every site and every reach.

``` r

library(ihydro)
library(tmap)
library(terra)
library(sf)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(whitebox)

tmap_options(component.autoscale = FALSE)
future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_modelling")
dir.create(ex_loc, showWarnings = FALSE)

toy_dem <- ex_data("elev_ned_30m.tif")
sites <- ex_data("sites_nc.shp")
terra::writeRaster(toy_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)

# Stream network, sampling sites and pairwise distances
hydro_out <- process_hydrology(
  dem = toy_dem,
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
  pwise_all_links = TRUE
)

stream_lines <- read_ihydro(hydro_out, "stream_lines")
stream_links <- read_ihydro(hydro_out, "stream_links")
snapped_points <- read_ihydro(hydro_out, "snapped_points")

# Layers of interest
ex_data("landuse_r.tif") |>
  setNames("LC") |>
  writeRaster(file.path(ex_loc, "LC.tif"), overwrite = TRUE)
writeVector(ex_data("geology.shp"), file.path(ex_loc, "geology.shp"), overwrite = TRUE)
ex_data("pointsources.shp") |>
  st_as_sf() |>
  mutate(pointsource = "pontsrc") |>
  st_buffer(60) |>
  write_sf(file.path(ex_loc, "pointsources.shp"))
wbt_slope(dem = file.path(ex_loc, "toy_dem.tif"), output = file.path(ex_loc, "slope.tif"))

output_filename_loi <- file.path(ex_loc, "Processed_loi.gpkg")
loi_combined <- process_loi(
  dem = toy_dem,
  num_inputs = list(slope = file.path(ex_loc, "slope.tif")),
  cat_inputs = list(
    landcover = file.path(ex_loc, "LC.tif"),
    geology = file.path(ex_loc, "geology.shp"),
    pointsources = file.path(ex_loc, "pointsources.shp")
  ),
  variable_names = list(geology = "GEO_NAME", pointsources = "pontsrc"),
  output_filename = output_filename_loi
)

# Attributes at the sampling sites
final_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "sample_points_wgtattr.csv"),
  loi_file = output_filename_loi,
  sample_points = snapped_points$site_id,
  weighting_scheme = c("lumped", "iFLS", "iFLO", "HAiFLO", "HAiFLS"),
  loi_numeric_stats = c("mean", "sd", "min", "max")
)

# Attributes for every reach
Processed_HW <- prep_weights(
  input = hydro_out,
  output_filename = file.path(ex_loc, "Processed_HW_out.gpkg"),
  weighting_scheme = c("iFLS", "iFLO", "HAiFLO", "HAiFLS")
)
final_attributes_all <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "all_reaches_wgtattr.csv"),
  loi_file = output_filename_loi,
  iDW_file = Processed_HW,
  weighting_scheme = c("lumped", "iFLS", "iFLO", "HAiFLO", "HAiFLS"),
  loi_numeric_stats = c("mean", "sd", "min", "max")
)
```

## A random forest model

### Assemble the data

The response (`value`) of the example sites, joined to their attributes.
Each site also gets a group of neighbouring sites (`spatial_group`), for
the spatial cross-validation folds: the clusters of the in-stream
distances between the sites, from
[`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md).
The spatial predictors are not in this table: they are made from the
response, and are computed inside the model’s recipe (below).

``` r

response_table <- sites |>
  st_as_sf() |>
  as_tibble() |>
  select(site_id, value) |>
  mutate(site_id = as.character(site_id)) |>
  inner_join(snapped_points |> as_tibble() |> select(site_id, link_id), by = "site_id")

head(response_table)
#> # A tibble: 6 × 3
#>   site_id value link_id
#>   <chr>   <dbl> <chr>  
#> 1 1           1 1088.1 
#> 2 4           1 1073.1 
#> 3 5           1 1037.1 
#> 4 7           1 1036.1 
#> 5 8           1 1059.1 
#> 6 11          2 1056.1

# Groups of neighbouring sites, for spatial cross-validation: clusters of the
# in-stream distances between the sites. pairwise_matrix() gives one matrix
# for each stream network, as sites of different networks have no distance
# along the streams. Here they are put twice as far apart as any two sites of
# a network, so that a group never spans two networks.
site_distances <- pairwise_matrix(hydro_out, link_id = response_table$link_id)
sapply(site_distances, nrow)
#> 971 644 
#>  45  15

far_apart <- 2 * max(unlist(site_distances))
spatial_groups <- combine_networks(site_distances, between = far_apart) |>
  as.dist() |>
  hclust() |>
  cutree(k = 5)

comb_data <- response_table |>
  left_join(final_attributes |> mutate(site_id = as.character(site_id)), by = c("site_id", "link_id")) |>
  mutate(spatial_group = unname(spatial_groups[link_id]))

table(comb_data$spatial_group)
#> 
#>  1  2  3  4  5 
#>  9 18 18  5 10

head(comb_data)
#> # A tibble: 6 × 96
#>   site_id value link_id slope_lumped_mean slope_lumped_sd slope_lumped_min
#>   <chr>   <dbl> <chr>               <dbl>           <dbl>            <dbl>
#> 1 1           1 1088.1               3.02            1.45           0.213 
#> 2 4           1 1073.1               3.37            1.74           0.105 
#> 3 5           1 1037.1               2.55            1.61           0.0323
#> 4 7           1 1036.1               2.76            1.76           0.0323
#> 5 8           1 1059.1               3.24            1.89           0.0323
#> 6 11          2 1056.1               3.41            2.22           0.0323
#> # ℹ 90 more variables: slope_lumped_max <dbl>, LC_1_lumped_prop <dbl>,
#> #   LC_2_lumped_prop <dbl>, LC_3_lumped_prop <dbl>, LC_4_lumped_prop <dbl>,
#> #   LC_5_lumped_prop <dbl>, LC_6_lumped_prop <dbl>, LC_7_lumped_prop <dbl>,
#> #   GEO_NAME_CZfg_lumped_prop <dbl>, GEO_NAME_CZbg_lumped_prop <dbl>,
#> #   GEO_NAME_CZam_lumped_prop <dbl>, GEO_NAME_Km_lumped_prop <dbl>,
#> #   GEO_NAME_CZg_lumped_prop <dbl>, GEO_NAME_CZve_lumped_prop <dbl>,
#> #   GEO_NAME_CZig_lumped_prop <dbl>, GEO_NAME_CZlg_lumped_prop <dbl>, …
```

### Define the model and the cross-validation strategies

Sites near each other on the network tend to be alike, so what was
measured at the neighbouring sites helps to predict a site.
[`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
adds such predictors to the recipe: the mean of the response at the
*other* sites, weighted by a kernel that falls with in-stream distance
(to 37% at 2 km here). Three of them are added, which differ in the
sites that count as neighbours: those upstream of a site, those
downstream of it, and all sites of the network (including those on other
branches).

These predictors are made from the response, so they must never see the
observations a model is evaluated on. As a recipe step they cannot: the
step takes its observations from the data the recipe is prepared on,
which inside cross-validation is the analysis set of each fold. A
held-out site gets its autocovariates from that fold’s training sites,
and its own value is not read. (Computing them once, from all sites,
before splitting the data would leak every held-out value into the
predictors of its neighbours.)

``` r

library(tidymodels)
library(ranger)

# Tune the 3 main parameters
rf_mod <- rand_forest(trees = tune(), mtry = tune(), min_n = tune()) |>
  set_engine(
    "ranger",
    keep.inbag = TRUE,
    quantreg = TRUE,
    splitrule = "extratrees",
    num.random.splits = 25
  ) |>
  set_mode("regression")

# Column roles and preprocessing
recip <- recipe(
  x = comb_data |>
    select(
      -spatial_group,
      -contains("site_id"),
      -contains("pour_point_id"),
      -contains("status")
    )
) |>
  update_role(everything(), new_role = "predictor") |>
  update_role(value, new_role = "outcome") |>
  update_role(link_id, new_role = "id") |> # says which reach a row is; not a predictor
  # the response at the neighbouring sites: upstream, downstream, and all
  step_autocovariate(value, input = hydro_out, range = 2000, direction = "upstream") |>
  step_autocovariate(value, input = hydro_out, range = 2000, direction = "downstream") |>
  step_autocovariate(value, input = hydro_out, range = 2000) |>
  step_nzv(contains("lumped"), contains("iFLS"), contains("iFLO")) # near-zero variance

set.seed(1234)
cv_strats <- list(
  # random folds
  standard = vfold_cv(comb_data, v = 5),
  # one fold for each group of neighbouring sites
  spatial = group_vfold_cv(comb_data, group = spatial_group)
)

# Hold-out sites of each fold
fold_map <- function(split, i, label) {
  tm_shape(stream_lines) +
    tm_lines(col = "blue", col_alpha = 0.3, lwd = 2) +
    tm_shape(stream_links |> filter(link_id %in% assessment(split)$link_id)) +
    tm_dots(size = 0.3, col = "black", lwd = 1) +
    tm_title(paste(label, "CV", i)) +
    tm_layout(frame = FALSE)
}

tmap_arrange(
  c(
    imap(cv_strats$spatial$splits, fold_map, label = "Spatial"),
    imap(cv_strats$standard$splits, fold_map, label = "Standard")
  ),
  ncol = 5
)
```

![](modelling_files/figure-html/unnamed-chunk-5-1.png)

The spatial cross-validation hold-out sites cluster together, whereas
the standard ones are spread across the region. Depending on the purpose
of the model, one may be preferred over the other.

### Tune

``` r

wf <- workflow() |>
  add_model(rf_mod) |>
  add_recipe(recip)

# tune_grid() runs in parallel with a foreach backend
library(doParallel)
cl <- makeCluster(min(4, parallel::detectCores()))
registerDoParallel(cl)
set.seed(1234)

par_info <- hardhat::extract_parameter_set_dials(rf_mod) |>
  finalize(bake(prep(recip, comb_data), new_data = NULL, all_predictors())) |>
  update(trees = dials::trees(range = c(100L, 1000L))) # enough trees for quantile predictions

final_out <- map(
  cv_strats,
  ~ tune_grid(
    wf,
    resamples = .,
    metrics = metric_set(mae, rmse, rsq),
    param_info = par_info,
    grid = 200 # 200 random hyper-parameter configurations
  )
)

stopCluster(cl)

map_dfr(final_out, show_best, n = 5, metric = "mae", .id = "Cross-validation strategy")
#> # A tibble: 10 × 10
#>    `Cross-validation strategy`  mtry trees min_n .metric .estimator  mean     n
#>    <chr>                       <int> <int> <int> <chr>   <chr>      <dbl> <int>
#>  1 standard                       44   231     5 mae     standard    2.20     5
#>  2 standard                        8   488     4 mae     standard    2.22     5
#>  3 standard                       53   339     3 mae     standard    2.22     5
#>  4 standard                       28   638     5 mae     standard    2.23     5
#>  5 standard                       24   981     4 mae     standard    2.23     5
#>  6 spatial                        70   104     2 mae     standard    2.31     5
#>  7 spatial                        44   231     5 mae     standard    2.36     5
#>  8 spatial                        64   552     5 mae     standard    2.37     5
#>  9 spatial                        45   335    10 mae     standard    2.37     5
#> 10 spatial                        59   204    15 mae     standard    2.38     5
#> # ℹ 2 more variables: std_err <dbl>, .config <chr>
map_dfr(final_out, show_best, n = 5, metric = "rsq", .id = "Cross-validation strategy")
#> # A tibble: 10 × 10
#>    `Cross-validation strategy`  mtry trees min_n .metric .estimator  mean     n
#>    <chr>                       <int> <int> <int> <chr>   <chr>      <dbl> <int>
#>  1 standard                       36   226    13 rsq     standard   0.329     5
#>  2 standard                       64   552     5 rsq     standard   0.328     5
#>  3 standard                       45   335    10 rsq     standard   0.327     5
#>  4 standard                       68   484    12 rsq     standard   0.322     5
#>  5 standard                       58  1000     9 rsq     standard   0.321     5
#>  6 spatial                         1   312    12 rsq     standard   0.269     5
#>  7 spatial                         1   208     7 rsq     standard   0.224     5
#>  8 spatial                        50   199    23 rsq     standard   0.222     5
#>  9 spatial                        47   267    17 rsq     standard   0.218     5
#> 10 spatial                        44   231     5 rsq     standard   0.215     5
#> # ℹ 2 more variables: std_err <dbl>, .config <chr>
```

We expect standard cross-validation to be more accurate than spatial
cross-validation: its held-out sites have training sites near them, so
their autocovariates carry information, whereas the held-out sites of a
spatial fold have few training sites nearby and their autocovariates
stay close to the overall mean. Spatial cross-validation shows the
accuracy to expect when predicting beyond the areas where data were
collected.

### Fit the final model

The final model uses the hyper-parameters with the lowest mean absolute
error (MAE) under standard cross-validation. The spatially
cross-validated choice may predict better far from sampled areas, but
with so few samples that is hard to evaluate.

``` r

best_tunes <- map(final_out, select_best, metric = "mae")
best_tunes
#> $standard
#> # A tibble: 1 × 4
#>    mtry trees min_n .config          
#>   <int> <int> <int> <chr>            
#> 1    44   231     5 pre0_mod131_post0
#> 
#> $spatial
#> # A tibble: 1 × 4
#>    mtry trees min_n .config          
#>   <int> <int> <int> <chr>            
#> 1    70   104     2 pre0_mod199_post0

final_model <- finalize_workflow(wf, best_tunes$standard) |>
  fit(comb_data) |>
  extract_fit_engine()

# The recipe, prepared on all sites: its autocovariates are from all of them
prepared <- prep(recip, comb_data)

tibble(
  Observed = comb_data$value,
  Predicted = predict(final_model, data = bake(prepared, new_data = comb_data))$predictions
) |>
  ggplot(aes(x = Observed, y = Predicted)) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(limits = c(0, 10)) +
  scale_y_continuous(limits = c(0, 10)) +
  theme_bw()
```

![](modelling_files/figure-html/unnamed-chunk-7-1.png)

### Predict across the landscape

The prediction table holds the attributes of every reach. Baking the
prepared recipe adds the autocovariates of each reach, from the values
measured at the sampled sites (the distances from every reach are needed
for this: `pwise_all_links = TRUE` above):

``` r

prediction_data <- final_attributes_all |>
  tidyr::drop_na(c(everything(), -site_id))

# reaches with the highest values at the sites around them first
bake(prepared, new_data = prediction_data, link_id, starts_with("autocov")) |>
  arrange(desc(autocov_value))
#> # A tibble: 1,244 × 4
#>    link_id autocov_upstream_value autocov_downstream_value autocov_value
#>    <chr>                    <dbl>                    <dbl>         <dbl>
#>  1 1039                      6.45                     4.57          6.45
#>  2 1067                      6.38                     4.57          6.38
#>  3 999                       4.57                     7.08          6.35
#>  4 971                       6.34                     4.57          6.34
#>  5 1103                      6.08                     5.52          6.33
#>  6 251                       4.57                     4.57          6.31
#>  7 1078                      6.06                     5.50          6.30
#>  8 1047                      5.46                     6.02          6.29
#>  9 984                       5.37                     7.06          6.28
#> 10 223                       4.57                     6.88          6.28
#> # ℹ 1,234 more rows
```

A reach with no sampled site within reach of the kernel has the mean of
all sites as its autocovariate, which tells the model nothing about it.

The spread of the quantile predictions estimates the uncertainty. On the
map, reaches are coloured by their predicted value, their width shows
the uncertainty (interquartile range), and the sampled sites show their
measured value.

``` r

prediction_tbl <- tibble(link_id = prediction_data$link_id) |>
  bind_cols(
    predict(
      final_model,
      data = bake(prepared, new_data = prediction_data),
      type = "quantiles",
      quantiles = c(0.25, 0.5, 0.75)
    )$predictions |>
      as_tibble() |>
      setNames(c("p25", "p50", "p75"))
  ) |>
  mutate(Uncertainty = p75 - p25, Predicted = p50)

# Predictions are for whole reaches, so merge the lines split at sites
Streams <- stream_lines |>
  mutate(link_id = as.character(floor(as.numeric(link_id)))) |>
  group_by(link_id) |>
  summarize(geom = sf::st_union(geom)) |>
  ungroup() |>
  left_join(prediction_tbl, by = "link_id")

Points <- snapped_points |>
  inner_join(response_table |> select(site_id, Observed = value), by = "site_id")

tm_shape(Streams) +
  tm_lines(
    col = "Predicted",
    col.scale = tm_scale_intervals(values = "viridis", breaks = c(0, 2, 4, 6, 8, 10)),
    lwd = "Uncertainty",
    lwd.scale = tm_scale_continuous(values.scale = 3)
  ) +
  tm_shape(Points) +
  tm_dots(
    fill = "Observed",
    fill.scale = tm_scale_intervals(values = "viridis", breaks = c(0, 2, 4, 6, 8, 10)),
    size = 0.75
  ) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](modelling_files/figure-html/unnamed-chunk-9-1.png)

The share of the total stream length in each class of predicted value:

``` r

Streams |>
  mutate(strm_len = as.numeric(st_length(geom))) |>
  as_tibble() |>
  drop_na(Predicted) |>
  mutate(`Prediction group` = cut(Predicted, breaks = c(0, 2, 4, 6, 8, 10), include.lowest = TRUE)) |>
  group_by(`Prediction group`) |>
  summarize(share = sum(strm_len)) |>
  mutate(share = share / sum(share)) |>
  ggplot(aes(x = share, y = `Prediction group`)) +
  geom_col(fill = "#257de0", width = 0.7) +
  geom_text(aes(label = scales::percent(share, 1)), hjust = -0.15, size = 3.5) +
  scale_x_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Share of total stream length", y = "Predicted value") +
  theme_bw() +
  theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank())
```

![](modelling_files/figure-html/unnamed-chunk-10-1.png)

### Explain the model

DALEX evaluates machine learning models; Biecek and Burzykowski (2020)
explain its features in detail. We create explainers for the whole data
set and for two of the spatial folds (an upstream and a downstream
region), to compare inferences across regions.

``` r

library(DALEX)

# predictors and outcome only (not the column that identifies the reach)
model_data <- function(new_data) {
  bake(prepared, new_data = new_data, all_predictors(), all_outcomes())
}
final_data <- model_data(comb_data)
subset1_data <- model_data(assessment(cv_strats$spatial$splits[[1]]))
subset2_data <- model_data(assessment(cv_strats$spatial$splits[[3]]))

make_explainer <- function(data, label) {
  explain(
    final_model,
    data = data |> select(-value),
    y = data |> select(value),
    label = label,
    verbose = FALSE
  )
}

explainer_list <- list(
  `Full-Dataset` = make_explainer(final_data, "Full-Dataset"),
  `Subset 1` = make_explainer(subset1_data, "Subset 1"),
  `Subset 2` = make_explainer(subset2_data, "Subset 2")
)

# type = "ratio": importance as the ratio of the loss after permutation
imp_full <- lapply(explainer_list, feature_importance, B = 100, type = "ratio")

plot(imp_full, max_vars = 7, bar_width = 4)
```

![](modelling_files/figure-html/unnamed-chunk-11-1.png)

The plots show the importance of each predictor as the loss in accuracy
(RMSE) when it is permuted: the greater the loss, the more important the
predictor. As expected, the important predictors differ between regions.

With this many predictors, it is hard to say how important broader
groups are, e.g. land cover overall against geology, or local effects
(HAiFLO) against upstream effects (HAiFLS). Groups of predictors answer
that:

``` r

predictor_groups <- list(
  Autocorrelation = colnames(final_data)[grepl("^autocov", colnames(final_data))],
  Landcover = colnames(final_data)[grepl("^LC_", colnames(final_data))],
  Geology = colnames(final_data)[grepl("^GEO_NAME_", colnames(final_data))],
  Slope = colnames(final_data)[grepl("^slope_", colnames(final_data))]
)

weighting_groups <- list(
  lumped = colnames(final_data)[grepl("lumped", colnames(final_data))],
  iFLS = colnames(final_data)[grepl("_iFLS", colnames(final_data))],
  iFLO = colnames(final_data)[grepl("_iFLO", colnames(final_data))],
  HAiFLS = colnames(final_data)[grepl("HAiFLS", colnames(final_data))],
  HAiFLO = colnames(final_data)[grepl("HAiFLO", colnames(final_data))]
)

group_importance <- function(groups, label) {
  map(
    explainer_list,
    ~ feature_importance(
      .,
      label = paste(.$label, label),
      B = 100,
      variable_groups = groups,
      type = "ratio"
    )
  )
}

cowplot::plot_grid(
  plot(group_importance(predictor_groups, "Predictor Groups"), bar_width = 7, title = NULL, subtitle = ""),
  plot(group_importance(weighting_groups, "Weighting Groups"), bar_width = 7, title = NULL, subtitle = ""),
  ncol = 2
)
```

![](modelling_files/figure-html/unnamed-chunk-12-1.png)

These show the relative importance of the predictor groups and weighting
schemes for the three subsets of data. DALEX has many more ways to
explore a model.

For a model that accounts for autocorrelation along the network
directly, see
[`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md).

## References

Biecek, P., & Burzykowski, T. (2020). Explanatory Model Analysis.
<https://ema.drwhy.ai/>
