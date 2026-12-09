# Spatial stream network models with SSN2

Spatial stream network (SSN) models (Ver Hoef and Peterson 2010) account
for the autocorrelation of sites along a stream network directly,
through covariances that follow the network:

- **tail-up**: only between flow-connected sites, weighted by how much
  flow they share (here, upstream catchment area);
- **tail-down**: between all sites on the network, by in-stream
  distance;
- **Euclidean**: by straight-line distance, for processes that ignore
  the network.

[`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
converts an **ihydro** stream network into an `SSN` object with the
**SSNbler** workflow (Peterson *et al.* 2024), ready for **SSN2**
(Dumelle *et al.* 2024).

## Setup

The network, sampling sites and landscape attributes, built as in
[`vignette("ihydro")`](https://p-schaefer.github.io/ihydro/articles/ihydro.md):

``` r

library(ihydro)
library(SSN2)
library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(tmap)

tmap_options(component.autoscale = FALSE)
future::plan(future::multisession(workers = min(4, future::availableCores())))

ex_loc <- file.path(tempdir(), "ihydro_ssn")
dir.create(ex_loc, showWarnings = FALSE)

toy_dem <- ex_data("elev_ned_30m.tif")
sites <- ex_data("sites_nc.shp")

hydro_out <- process_hydrology(
  dem = toy_dem,
  output_filename = file.path(ex_loc, "hydrology.gpkg"),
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
  break_on_noSnap = FALSE
)
snapped_points <- read_ihydro(hydro_out, "snapped_points")

# Layers of interest
ex_data("landuse_r.tif") |>
  setNames("LC") |>
  writeRaster(file.path(ex_loc, "LC.tif"), overwrite = TRUE)
writeRaster(toy_dem, file.path(ex_loc, "toy_dem.tif"), overwrite = TRUE)
whitebox::wbt_slope(dem = file.path(ex_loc, "toy_dem.tif"), output = file.path(ex_loc, "slope.tif"))

loi <- process_loi(
  dem = toy_dem,
  num_inputs = list(slope = file.path(ex_loc, "slope.tif")),
  cat_inputs = list(landcover = file.path(ex_loc, "LC.tif")),
  output_filename = file.path(ex_loc, "loi.gpkg")
)

# Attributes at the sites, and for every reach
site_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "site_attributes.csv"),
  loi_file = loi$outfile,
  sample_points = snapped_points$site_id,
  weighting_scheme = c("lumped", "HAiFLO"),
  loi_numeric_stats = "mean"
)
reach_attributes <- fasttrib_points(
  input = hydro_out,
  out_filename = file.path(ex_loc, "reach_attributes.csv"),
  loi_file = loi$outfile,
  weighting_scheme = c("lumped", "HAiFLO"),
  loi_numeric_stats = "mean"
)
```

## Build the SSN object

Observed and prediction sites are tables with a `link_id` column, such
as the output of
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md).
They are placed at the downstream end of their link. Here the observed
sites are the sampling sites with their measured `value`, and the
prediction sites are the reaches without a sampling site. Prediction
sites are limited to reaches whose covariates fall within the range seen
at the sampling sites, to avoid extrapolating the model.

``` r

obs <- sites |>
  st_as_sf() |>
  st_drop_geometry() |>
  mutate(site_id = as.character(site_id)) |>
  select(site_id, value) |>
  inner_join(site_attributes, by = "site_id")

in_obs_range <- function(x, var) between(x, min(obs[[var]]), max(obs[[var]]))

pred <- reach_attributes |>
  filter(
    is.na(site_id),
    in_obs_range(slope_lumped_mean, "slope_lumped_mean"),
    in_obs_range(LC_5_lumped_prop, "LC_5_lumped_prop"),
    in_obs_range(LC_6_lumped_prop, "LC_6_lumped_prop")
  )

ssn_obj <- ihydro_to_ssn(
  ihydro_obj = hydro_out,
  obs = obs,
  pred = pred,
  lsn_path = file.path(ex_loc, "lsn"), # SSNbler working files
  ssn_path = file.path(ex_loc, "ihydro.ssn"),
  verbose = FALSE
)

ssn_obj
#> Object of class SSN
#> 
#> Object includes observations on 29 variables across 60 sites within the bounding box
#>   xmin   ymin   xmax   ymax 
#> 630015 215015 644985 228485 
#> 
#> Object also includes 1 set of prediction points with 1056 locations
#> 
#> Variable names are (found using ssn_names(object)):
#> $obs
#>  [1] "rid"               "pid"               "link_id"          
#>  [4] "site_id"           "value"             "slope_lumped_mean"
#>  [7] "LC_1_lumped_prop"  "LC_2_lumped_prop"  "LC_3_lumped_prop" 
#> [10] "LC_4_lumped_prop"  "LC_5_lumped_prop"  "LC_6_lumped_prop" 
#> [13] "LC_7_lumped_prop"  "slope_HAiFLO_mean" "LC_1_HAiFLO_prop" 
#> [16] "LC_2_HAiFLO_prop"  "LC_3_HAiFLO_prop"  "LC_4_HAiFLO_prop" 
#> [19] "LC_5_HAiFLO_prop"  "LC_6_HAiFLO_prop"  "LC_7_HAiFLO_prop" 
#> [22] "ratio"             "snapdist"          "upDist"           
#> [25] "afvArea"           "locID"             "netID"            
#> [28] "geom"              "netgeom"          
#> 
#> $pred
#>  [1] "rid"               "pid"               "link_id"          
#>  [4] "site_id"           "slope_lumped_mean" "LC_1_lumped_prop" 
#>  [7] "LC_2_lumped_prop"  "LC_3_lumped_prop"  "LC_4_lumped_prop" 
#> [10] "LC_5_lumped_prop"  "LC_6_lumped_prop"  "LC_7_lumped_prop" 
#> [13] "slope_HAiFLO_mean" "LC_1_HAiFLO_prop"  "LC_2_HAiFLO_prop" 
#> [16] "LC_3_HAiFLO_prop"  "LC_4_HAiFLO_prop"  "LC_5_HAiFLO_prop" 
#> [19] "LC_6_HAiFLO_prop"  "LC_7_HAiFLO_prop"  "ratio"            
#> [22] "snapdist"          "upDist"            "afvArea"          
#> [25] "locID"             "netID"             "geom"             
#> [28] "netgeom"

# Hydrologic distance matrices between observed and prediction sites
ssn_create_distmat(ssn_obj, predpts = "pred", overwrite = TRUE)
```

The edges carry the additive function value `afvArea`, which sets the
tail-up weights: each edge’s share of the catchment area at the
confluences below it. Main stems get weights near 1, small tributaries
near 0.

``` r

tm_shape(ssn_obj$edges) +
  tm_lines(
    col = "afvArea",
    col.scale = tm_scale_continuous(values = "brewer.blues"),
    col.legend = tm_legend(title = "afvArea"),
    lwd = "afvArea",
    lwd.scale = tm_scale_continuous(values.scale = 3),
    lwd.legend = tm_legend_hide()
  ) +
  tm_shape(ssn_obj$obs) +
  tm_dots(fill = "#f47230", size = 0.4, col = "black") +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](ssn_files/figure-html/unnamed-chunk-4-1.png)

## Is there spatial structure?

A Torgegram (Zimmerman and Ver Hoef 2017) shows the semivariance of the
response against distance, separately for flow-connected,
flow-unconnected and Euclidean pairs. Semivariance rising with distance
means nearby sites are more alike; the type of pairs where it rises
suggests which covariances to include.

``` r

tg <- Torgegram(
  value ~ slope_lumped_mean + LC_5_lumped_prop + LC_6_lumped_prop,
  ssn_obj,
  type = c("flowcon", "flowuncon", "euclid")
)

bind_rows(
  tg$flowcon |> mutate(type = "Flow connected"),
  tg$flowuncon |> mutate(type = "Flow unconnected"),
  tg$euclid |> mutate(type = "Euclidean")
) |>
  ggplot(aes(dist / 1000, gamma)) +
  geom_line(colour = "grey60") +
  geom_point(aes(size = np), colour = "#257de0") +
  scale_size_area(name = "Pairs", max_size = 5) +
  facet_wrap(~type, nrow = 1) +
  labs(x = "Distance (km)", y = "Semivariance") +
  theme_bw() +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())
```

![](ssn_files/figure-html/unnamed-chunk-5-1.png)

Here the semivariance rises with distance between flow-connected sites,
but not between flow-unconnected or Euclidean pairs, which points to a
tail-up covariance.

## Fit the model

The response is a count from 1 to 10, so we fit a Poisson model with
[`ssn_glm()`](https://usepa.github.io/SSN2/reference/ssn_glm.html),
using mean slope and the proportions of landcover classes 5 and 6 in the
upstream catchment as covariates, and a tail-up covariance with weights
from catchment area:

``` r

ssn_mod <- ssn_glm(
  value ~ slope_lumped_mean + LC_5_lumped_prop + LC_6_lumped_prop,
  ssn.object = ssn_obj,
  family = "poisson",
  tailup_type = "exponential",
  taildown_type = "none",
  euclid_type = "none",
  additive = "afvArea"
)

summary(ssn_mod)
#> 
#> Call:
#> ssn_glm(formula = value ~ slope_lumped_mean + LC_5_lumped_prop + 
#>     LC_6_lumped_prop, ssn.object = ssn_obj, family = "poisson", 
#>     tailup_type = "exponential", taildown_type = "none", euclid_type = "none", 
#>     additive = "afvArea")
#> 
#> Deviance Residuals:
#>      Min       1Q   Median       3Q      Max 
#> -2.05119 -0.65088  0.04166  0.40905  1.67224 
#> 
#> Coefficients (fixed):
#>                   Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)        1.14219    0.31226   3.658 0.000254 ***
#> slope_lumped_mean  0.20477    0.08306   2.465 0.013688 *  
#> LC_5_lumped_prop  -1.18090    0.37831  -3.122 0.001799 ** 
#> LC_6_lumped_prop  25.26073    9.17730   2.753 0.005914 ** 
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Pseudo R-squared: 0.2136
#> 
#> Coefficients (covariance):
#>               Effect     Parameter   Estimate
#>   tailup exponential  de (parsill)  1.674e-01
#>   tailup exponential         range  1.096e+04
#>               nugget        nugget  1.000e-04
#>           dispersion    dispersion  1.000e+00

# Share of the variance explained by the covariates and by each covariance
varcomp(ssn_mod)
#> # A tibble: 5 × 2
#>   varcomp            proportion
#>   <chr>                   <dbl>
#> 1 Covariates (PR-sq)   0.214   
#> 2 tailup_de            0.786   
#> 3 taildown_de          0       
#> 4 euclid_de            0       
#> 5 nugget               0.000469
```

On the log scale of the model, the tail-up covariance accounts for 79%
of the variance and the covariates for 21%.

Other covariance structures can be compared with
[`glances()`](https://usepa.github.io/spmodel/reference/glances.html),
e.g. adding a tail-down component:

``` r

ssn_mod_td <- update(ssn_mod, taildown_type = "exponential")

glances(ssn_mod, ssn_mod_td)
#> # A tibble: 2 × 11
#>   model          n     p  npar value   AIC  AICc   BIC logLik deviance
#>   <chr>      <int> <dbl> <int> <dbl> <dbl> <dbl> <dbl>  <dbl>    <dbl>
#> 1 ssn_mod       60     4     3  275.  281.  281.  287.  -137.     37.8
#> 2 ssn_mod_td    60     4     5  274.  284.  285.  294.  -137.     35.9
#> # ℹ 1 more variable: pseudo.r.squared <dbl>
```

The tail-down component does not improve the fit (higher AIC), so we
keep the simpler model.

## Cross-validation

Leave-one-out cross-validation predicts each site from all the others:

``` r

cv <- loocv(ssn_mod, cv_predict = TRUE, type = "response")
cv$stats
#> # A tibble: 1 × 4
#>    bias  MSPE RMSPE   RAV
#>   <dbl> <dbl> <dbl> <dbl>
#> 1 0.186  5.15  2.27 0.372

cv_df <- tibble(
  observed = obs$value[match(ssn_obj$obs$site_id, obs$site_id)],
  predicted = cv$cv_predict
)

cv_df |>
  ggplot(aes(observed, predicted)) +
  geom_abline(colour = "grey50") +
  geom_point(colour = "#257de0", size = 2, alpha = 0.8) +
  coord_equal() +
  labs(x = "Observed value", y = "Leave-one-out prediction") +
  theme_bw() +
  theme(panel.grid.minor = element_blank())
```

![](ssn_files/figure-html/unnamed-chunk-10-1.png)

The leave-one-out predictions follow the observed values (r² = 0.46,
root mean squared prediction error 2.3), but with considerable scatter.
With only 60 sites, part of the variation remains unexplained by the
covariates and the network.

## Predict

Predictions, on the scale of the response, for the reaches without a
sampling site (circles), with the observed sites (triangles):

``` r

ssn_pred <- augment(
  ssn_mod,
  newdata = "pred",
  type.predict = "response",
  interval = "prediction"
)

tm_shape(ssn_obj$edges) +
  tm_lines(col = "grey60", lwd = 1) +
  tm_shape(ssn_pred) +
  tm_dots(
    fill = ".fitted",
    fill.scale = tm_scale_continuous(values = "viridis"),
    fill.legend = tm_legend(title = "Predicted value"),
    size = 0.3
  ) +
  tm_shape(ssn_obj$obs) +
  tm_dots(
    fill = "value",
    fill.scale = tm_scale_continuous(values = "viridis"),
    fill.legend = tm_legend_hide(),
    shape = 24,
    size = 0.6
  ) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](ssn_files/figure-html/unnamed-chunk-11-1.png)

The width of the 95% prediction intervals shows where predictions are
least certain:

``` r

tm_shape(ssn_obj$edges) +
  tm_lines(col = "grey60", lwd = 1) +
  tm_shape(ssn_pred |> mutate(interval_width = .upper - .lower)) +
  tm_dots(
    fill = "interval_width",
    fill.scale = tm_scale_continuous(values = "brewer.or_rd"),
    fill.legend = tm_legend(title = "Width of the 95%\nprediction interval"),
    size = 0.3
  ) +
  tm_shape(ssn_obj$obs) +
  tm_dots(fill = "black", shape = 24, size = 0.6) +
  tm_layout(legend.outside = TRUE, frame = FALSE)
```

![](ssn_files/figure-html/unnamed-chunk-12-1.png)

## References

Dumelle, M., Peterson, E., Ver Hoef, J.M., Pearse, A., & Isaak, D.
(2024). SSN2: The next generation of spatial stream network modeling in
R. Journal of Open Source Software, 9(99), 6389.
<https://doi.org/10.21105/joss.06389>

Peterson, E., Dumelle, M., Pearse, A., Teleki, D., & Ver Hoef, J.M.
(2024). SSNbler: Assemble SSN objects in R. R package.
<https://CRAN.R-project.org/package=SSNbler>

Ver Hoef, J.M., & Peterson, E.E. (2010). A moving average approach for
spatial statistical models of stream networks. Journal of the American
Statistical Association, 105(489), 6–18.
<https://doi.org/10.1198/jasa.2009.ap08248>

Zimmerman, D. L., & Ver Hoef, J. M. (2017). The Torgegram for fluvial
variography: characterizing spatial dependence on stream networks.
Journal of Computational and Graphical Statistics, 26(2), 253–264.
<https://doi.org/10.1080/10618600.2016.1247006>
