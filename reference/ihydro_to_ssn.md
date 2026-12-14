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
sites_fp <- file.path(tempdir(), "sites.shp")
terra::writeVector(sites, sites_fp, overwrite = TRUE)

hy <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = sites_fp,
  site_id_col = "site_id",
  snap_distance = 250L,
  break_on_noSnap = FALSE,
  output_filename = file.path(tempdir(), "hydro.gpkg"),
  return_products = FALSE
)
#> Error in process_flowdir(dem = dem, threshold = threshold, burn_streams = burn_streams,     burn_method = burn_method, burn_depth = burn_depth, burn_slope_dist = burn_slope_dist,     burn_slope_depth = burn_slope_depth, burn_slope_shape = burn_slope_shape,     stream_heads = stream_heads, virtual_dist = virtual_dist,     min_length = min_length, depression_corr = depression_corr,     breach_dist = breach_dist, return_products = return_products,     output_filename = output_filename, temp_dir = temp_dir, compress = compress,     verbose = verbose, ...): `output_filename` already exists.
lc_fp <- file.path(tempdir(), "LC.tif")
terra::writeRaster(ex_data("landuse_r.tif"), lc_fp, overwrite = TRUE)
loi <- process_loi(input = hy, cat_inputs = list(landcover = lc_fp))
#> Error: object 'hy' not found
attr <- fasttrib_points(hy, weighting_scheme = c("lumped", "HAiFLO"))
#> Error: object 'hy' not found

# observed sites: links with a sampling point and a response
resp <- sf::st_drop_geometry(sf::read_sf(sites_fp))
resp$site_id <- as.character(resp$site_id)
obs <- merge(attr[!is.na(attr$site_id), ], resp[, c("site_id", "value")])
#> Error in (function (cond) .Internal(C_tryCatchHelper(addr, 1L, cond)))(structure(list(message = "object of type 'builtin' is not subsettable",     call = attr$site_id, object = .Primitive("attr")), class = c("notSubsettableError", "error", "condition"))): error in evaluating the argument 'x' in selecting a method for function 'merge': object of type 'builtin' is not subsettable
# prediction sites: all other links
pred <- attr[is.na(attr$site_id), ]
#> Error in attr$site_id: object of type 'builtin' is not subsettable

ssn <- ihydro_to_ssn(hy, obs = obs, pred = pred)
#> Error: object 'hy' not found

ssn_create_distmat(ssn, predpts = "pred", overwrite = TRUE)
#> Error: object 'ssn' not found
mod <- ssn_lm(
  value ~ LC_5_HAiFLO_prop,
  ssn.object = ssn,
  tailup_type = "exponential",
  euclid_type = "exponential",
  additive = "afvArea"
)
#> Error: object 'ssn' not found
summary(mod)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'summary': object 'mod' not found
predict(mod, newdata = "pred")
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'object' in selecting a method for function 'predict': object 'mod' not found
# }
```
