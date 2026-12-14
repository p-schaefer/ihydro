# Convert an ihydro stream network to an SSN object

Builds a spatial stream network (SSN) object from the stream lines of an
`ihydro` object with the 'SSNbler' workflow, ready for spatial stream
network models in 'SSN2' (e.g.
[`SSN2::ssn_lm()`](https://usepa.github.io/SSN2/reference/ssn_lm.html)
with tail-up covariances). Observed and prediction sites are placed at
the downstream end (outlet) of their stream link.

## Usage

``` r
ihydro_to_ssn(
  ihydro_obj,
  obs = NULL,
  pred = NULL,
  lsn_path = NULL,
  ssn_path = NULL,
  verbose = FALSE
)
```

## Arguments

- ihydro_obj:

  An `ihydro` object (from
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  or
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  followed by
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)).

- obs:

  Observed sites: a data frame with a `link_id` column (e.g. the output
  of
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  joined to response data). All other columns are kept as site
  attributes. Sites are placed at their link's outlet. An `sf` point
  object is used as given (its own geometry is snapped to the network).
  `NULL` for none.

- pred:

  Prediction sites, in the same form as `obs` (e.g.
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  for all links). Stored in the SSN object as the prediction set
  `"pred"`. `NULL` for none.

- lsn_path:

  Directory for the SSNbler landscape network files. It is created if it
  does not exist. Defaults to a new temporary directory.

- ssn_path:

  Path of the `.ssn` directory to write. Defaults to
  `file.path(lsn_path, "ihydro.ssn")`. Overwritten if it exists.

- verbose:

  Logical. If `TRUE`, progress messages are printed, also by the SSNbler
  functions. Default `FALSE`.

## Value

An `SSN` object (see
[`SSN2::ssn_import()`](https://usepa.github.io/SSN2/reference/ssn_import.html))
with

- `edges`: the stream lines with the ihydro link attributes, `rid`,
  `Length`, `upDist`, `area`, `areaPI` and `afvArea`;

- `obs`: the observed sites (if `obs` was given), with `upDist` and
  `afvArea`;

- `preds$pred`: the prediction sites (if `pred` was given);

- `path`: `ssn_path`.

## Details

The steps follow the SSNbler workflow
(<https://pet221.github.io/SSNbler/articles/introduction.html>):

1.  **Edges.** `stream_lines` are joined to the link attributes
    (`stream_links_attr`) and to `area`, the upstream catchment area of
    each link (sum of `sbbsn_area` over its upstream subbasins). They
    are then converted with
    [`SSNbler::lines_to_lsn()`](https://rdrr.io/pkg/SSNbler/man/lines_to_lsn.html).
    `snap_tolerance` and `topo_tolerance` are both
    `sqrt(cell size) / 8`, well below the length of a stream link.

2.  **Topology.** If
    [`SSNbler::lines_to_lsn()`](https://rdrr.io/pkg/SSNbler/man/lines_to_lsn.html)
    reports topology errors (`node_errors.gpkg`), the function tries
    once to repair them: it moves the end of the offending tributary
    onto the nearest line and splits that line there. It then rebuilds
    the network, and stops if any errors remain.

3.  **Upstream distance and additive function values of edges** with
    [`SSNbler::updist_edges()`](https://rdrr.io/pkg/SSNbler/man/updist_edges.html)
    (`calc_length = TRUE`, giving `Length` and `upDist`) and
    [`SSNbler::afv_edges()`](https://rdrr.io/pkg/SSNbler/man/afv_edges.html).
    The influence column is `area`, so tail-up weights are proportional
    to catchment area (`areaPI`, `afvArea`).

4.  **Sites.** `obs` and `pred` are placed at their link outlets
    (`stream_links`) and moved onto the edge of their own link (by
    `link_id`), at least half a cell from either end of it (at most half
    the edge length). This adds the `rid`, `ratio` and `snapdist`
    columns of
    [`SSNbler::sites_to_lsn()`](https://rdrr.io/pkg/SSNbler/man/sites_to_lsn.html).
    Then
    [`SSNbler::updist_sites()`](https://rdrr.io/pkg/SSNbler/man/updist_sites.html)
    and
    [`SSNbler::afv_sites()`](https://rdrr.io/pkg/SSNbler/man/afv_sites.html)
    add `upDist` and `afvArea`.

5.  **Assembly** with
    [`SSNbler::ssn_assemble()`](https://rdrr.io/pkg/SSNbler/man/ssn_assemble.html)
    into `ssn_path`, imported as an `SSN` object and validated with
    [`SSNbler::ssn_check()`](https://rdrr.io/pkg/SSNbler/man/ssn_check.html)
    (a warning is given if the object is not valid).

The steps are equivalent to running the SSNbler functions in the order
of the SSNbler introduction (sites added before the edge upstream
distances and AFVs), except for the site placement.
[`SSNbler::sites_to_lsn()`](https://rdrr.io/pkg/SSNbler/man/sites_to_lsn.html)
snaps a site to the nearest edge. A link outlet on a confluence is as
close to the sibling tributary as to its own link, so the site can land
on the wrong tributary. A site exactly on the end of an edge can also
get a `ratio` a rounding error below 0, which fails
[`SSNbler::ssn_check()`](https://rdrr.io/pkg/SSNbler/man/ssn_check.html).
Sites further than half a cell from the ends of their link are placed as
[`SSNbler::sites_to_lsn()`](https://rdrr.io/pkg/SSNbler/man/sites_to_lsn.html)
would place them. This is checked in
`tests/testthat/test-ihydro_to_ssn.R`.

All intermediate files (`edges.gpkg`, `nodes.gpkg`, `obs.gpkg`,
`pred.gpkg`, ...) are written to `lsn_path`.

## See also

[`SSN2::ssn_create_distmat()`](https://usepa.github.io/SSN2/reference/ssn_create_distmat.html),
[`SSN2::ssn_lm()`](https://usepa.github.io/SSN2/reference/ssn_lm.html)
and
[`SSN2::ssn_glm()`](https://usepa.github.io/SSN2/reference/ssn_glm.html)
for the models, and
[`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md).

## Examples

``` r
# \dontrun{
library(ihydro)
library(SSN2)

# hydrology with sampling points, and attributes for every link
sites <- ex_data("sites_nc.shp")
sites_fp <- tempfile(fileext = ".shp")
terra::writeVector(sites, sites_fp)

hy <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = sites_fp,
  site_id_col = "site_id",
  snap_distance = 250L,
  break_on_noSnap = FALSE,
  output_filename = tempfile(fileext = ".gpkg"),
  return_products = FALSE
)
#> Warning: Could not snap: 23, 30, 31, 59, 67
landcover <- ex_data("landuse_r.tif")
names(landcover) <- "LC"
lc_fp <- tempfile(fileext = ".tif")
terra::writeRaster(landcover, lc_fp)
loi <- process_loi(input = hy, cat_inputs = list(landcover = lc_fp))
attr <- fasttrib_points(hy, weighting_scheme = c("lumped", "HAiFLO"))

# observed sites: links with a sampling point and a response
resp <- sf::st_drop_geometry(sf::read_sf(sites_fp))
resp$site_id <- as.character(resp$site_id)
obs <- merge(attr[!is.na(attr$site_id), ], resp[, c("site_id", "value")])
# prediction sites: all other links
pred <- attr[is.na(attr$site_id), ]

ssn <- ihydro_to_ssn(hy, obs = obs, pred = pred)

ssn_create_distmat(ssn, predpts = "pred", overwrite = TRUE)
mod <- ssn_lm(
  value ~ LC_5_HAiFLO_prop,
  ssn.object = ssn,
  tailup_type = "exponential",
  euclid_type = "exponential",
  additive = "afvArea"
)
summary(mod)
#> 
#> Call:
#> ssn_lm(formula = value ~ LC_5_HAiFLO_prop, ssn.object = ssn, 
#>     tailup_type = "exponential", euclid_type = "exponential", 
#>     additive = "afvArea")
#> 
#> Residuals:
#>     Min      1Q  Median      3Q     Max 
#> -4.3400 -2.3892 -0.3856  2.7155  6.1025 
#> 
#> Coefficients (fixed):
#>                  Estimate Std. Error z value Pr(>|z|)    
#> (Intercept)         5.340      1.085   4.922 8.57e-07 ***
#> LC_5_HAiFLO_prop   -2.007      1.723  -1.165    0.244    
#> ---
#> Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
#> 
#> Pseudo R-squared: 0.02493
#> 
#> Coefficients (covariance):
#>               Effect     Parameter   Estimate
#>   tailup exponential  de (parsill)  5.025e+00
#>   tailup exponential         range  1.017e+04
#>   euclid exponential  de (parsill)  1.368e-02
#>   euclid exponential         range  6.832e+04
#>               nugget        nugget  4.369e+00
#> 
predict(mod, newdata = "pred")
#>        1        2        3        4        5        6        7        8 
#> 3.562862 3.398176 4.047279 4.877226 4.058525 4.827318 4.247252 4.212304 
#>        9       10       11       12       13       14       15       16 
#> 3.513099 4.478268 3.962450 3.337635 3.683687 3.931434 3.619553 4.017887 
#>       17       18       19       20       21       22       23       24 
#> 3.335001 4.455429 4.450788 4.435635 3.405536 3.890810 3.785227 3.685065 
#>       25       26       27       28       29       30       31       32 
#> 4.562841 4.841355 4.425360 3.968241 3.684592 2.373896 3.026357 3.655671 
#>       33       34       35       36       37       38       39       40 
#> 3.563897 2.204658 4.512312 7.505941 7.410688 7.414382 7.276446 4.718028 
#>       41       42       43       44       45       46       47       48 
#> 6.127980 5.204584 2.946895 4.622736 4.794558 6.548542 7.189335 7.909165 
#>       49       50       51       52       53       54       55       56 
#> 6.325917 2.877994 6.584523 3.400580 4.457617 6.212445 6.397582 2.789373 
#>       57       58       59       60       61       62       63       64 
#> 5.352151 3.792252 3.903957 4.743712 5.190145 3.357240 3.692488 5.169190 
#>       65       66       67       68       69       70       71       72 
#> 2.673972 4.690472 4.591384 5.462640 5.143663 4.344200 3.399116 2.350754 
#>       73       74       75       76       77       78       79       80 
#> 4.341595 2.398258 2.476300 5.487282 1.758409 1.076108 3.600815 7.164604 
#>       81       82       83       84       85       86       87       88 
#> 6.225223 1.757962 5.202633 5.300521 4.876229 4.866890 6.861494 3.468241 
#>       89       90       91       92       93       94       95       96 
#> 3.935167 3.518999 4.664188 5.121549 5.169572 4.453028 4.789544 3.431898 
#>       97       98       99 
#> 3.926534 3.413669 4.820710 
# }
```
