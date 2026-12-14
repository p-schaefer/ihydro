# Prepare inverse distance weights

Computes the weighting layers used by
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
for distance-weighted landscape attributes: stream-targeted weights
(iFLS, HAiFLS), which fall with the flow distance to the nearest stream,
and outlet-targeted weights (iFLO, HAiFLO), which fall with the flow
distance to the outlet of a catchment. The weights are written to a new
GeoPackage, which can be reused for any set of layers of interest.

## Usage

``` r
prep_weights(
  input,
  output_filename,
  sample_points = NULL,
  link_id = NULL,
  weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO"),
  inv_function = function(x) (x * 0.001 + 1)^-1,
  return_products = FALSE,
  mem_fraction = 0.5,
  temp_dir = NULL,
  verbose = FALSE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  or
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md).

- output_filename:

  Character. Path of the GeoPackage to write the weights to. It must end
  in `.gpkg` and not exist yet.

- sample_points:

  Character vector of site IDs (values of the `site_id_col` column given
  to
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)),
  or `NULL` (default).

- link_id:

  Character vector of link IDs, or `NULL` (default). With both
  `sample_points` and `link_id` `NULL`, the outlet-targeted weights of
  all links are computed; with both given, the links of either.

- weighting_scheme:

  Character vector. The weights to compute: any of `"iFLS"`, `"HAiFLS"`,
  `"iFLO"` and `"HAiFLO"`. Default: all of them.

- inv_function:

  Function of the flow distance (in meters) that gives the weight.
  Default `function(x) (x * 0.001 + 1)^-1`.

- return_products:

  Logical. If `TRUE`, the weight rasters are also returned in the
  result, one element per scheme: a single-layer `SpatRaster` for iFLS
  and HAiFLS, and for iFLO and HAiFLO a `SpatRaster` with one layer per
  unnested group. Default `FALSE`.

- mem_fraction:

  Not used (terra manages the memory of the per-group computations);
  kept for compatibility.

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

## Value

An `ihydro` object for the weight file. The GeoPackage holds the weight
rasters, the tables `weight_targets` (the targets with outlet-targeted
weights) and `weight_meta` (`inv_function`), and the polygon
`DEM_Extent`.

## Details

The weighting layers follow the definitions of
[`hydroweight::hydroweight()`](https://rdrr.io/pkg/hydroweight/man/hydroweight.html),
with distances measured along the D8 flow path of `dem_final` and
`inv()` = `inv_function`:

- **iFLS** = `inv(flow distance to the nearest stream cell)`.

- **HAiFLS** = `iFLS * (dem_accum_d8 + 1)`, with stream cells set to
  `NA`.

- **iFLO** = `inv(flow distance to the target's outlet)`, for the cells
  of the target's upstream subbasins (`NA` elsewhere).

- **HAiFLO** = `iFLO * (dem_accum_d8 + 1)`, with the outlet cell set to
  `NA`.

Stream-targeted weights are one raster each, for the whole DEM.
Outlet-targeted weights differ for every target, and are computed only
for the requested targets (`sample_points`, `link_id`), in parallel over
the workers of the current
[`future::plan()`](https://future.futureverse.org/reference/plan.html).
They are stored unnested: the weights of targets whose catchments do not
overlap share one raster, one per group of the `unnest_catchment` table
(see
[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)),
named `iFLO_unn_group<id>` and `HAiFLO_unn_group<id>`. The catchments of
a group that were not requested are `NA` in its raster. The targets are
listed in the table `weight_targets`, and
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
refuses an `iDW_file` that lacks the weights of its targets.

Weight files made by ihydro 0.0.3 and earlier used a different (and for
many catchments wrong) iFLO/HAiFLO definition and should be rebuilt.

## See also

[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md),
which uses the weights (and computes them in a temporary file when it is
given none), and
[`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md).

## Examples

``` r
# \dontrun{
# A stream network with sampling points, from the example data
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = file.path(tempdir(), "hydro.gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE
)
#> Error in process_flowdir(dem = dem, threshold = threshold, burn_streams = burn_streams,     burn_method = burn_method, burn_depth = burn_depth, burn_slope_dist = burn_slope_dist,     burn_slope_depth = burn_slope_depth, burn_slope_shape = burn_slope_shape,     stream_heads = stream_heads, virtual_dist = virtual_dist,     min_length = min_length, depression_corr = depression_corr,     breach_dist = breach_dist, return_products = return_products,     output_filename = output_filename, temp_dir = temp_dir, compress = compress,     verbose = verbose, ...): `output_filename` already exists.

weights <- prep_weights(
  input = hydro,
  output_filename = file.path(tempdir(), "weights.gpkg"),
  sample_points = c("1", "25", "80"),
  weighting_scheme = c("iFLS", "HAiFLS", "iFLO", "HAiFLO")
)
#> Error: object 'hydro' not found

ihydro_layers(weights)
#> Error in .check_ihydro(input): `input` must be of class <ihydro>.

# The stream-targeted weights of the whole DEM
terra::plot(read_ihydro(weights, "iFLS"))
#> Error in (function (cond) .Internal(C_tryCatchHelper(addr, 1L, cond)))(structure(list(message = "`ihydro` must be of class \033[34m<ihydro>\033[39m.",     trace = structure(list(call = list(pkgdown::build_site_github_pages(new_process = FALSE,         install = FALSE, run_dont_run = TRUE), build_site(pkg,         preview = FALSE, install = install, new_process = new_process,         ...), build_site_local(pkg = pkg, examples = examples,         run_dont_run = run_dont_run, seed = seed, lazy = lazy,         override = override, preview = preview, devel = devel,         quiet = quiet), build_reference(pkg, lazy = lazy, examples = examples,         run_dont_run = run_dont_run, seed = seed, override = override,         preview = FALSE, devel = devel), unwrap_purrr_error(purrr::map(topics,         build_reference_topic, pkg = pkg, lazy = lazy, examples_env = examples_env,         run_dont_run = run_dont_run)), withCallingHandlers(code,         purrr_error_indexed = function(err) {            cnd_signal(err$parent)        }), purrr::map(topics, build_reference_topic, pkg = pkg,         lazy = lazy, examples_env = examples_env, run_dont_run = run_dont_run),         map_("list", .x, .f, ..., .progress = .progress), with_indexed_errors(i = i,             names = names, error_call = .purrr_error_call, call_with_cleanup(map_impl,                 environment(), .type, .progress, n, names, i)),         withCallingHandlers(expr, error = function(cnd) {            if (i == 0L) {            }            else {                message <- c(i = "In index: {i}.")                if (!is.null(names) && !is.na(names[[i]]) &&                   names[[i]] != "") {                  name <- names[[i]]                  message <- c(message, i = "With name: {name}.")                }                else {                  name <- NULL                }                cli::cli_abort(message, location = i, name = name,                   parent = cnd, call = error_call, class = "purrr_error_indexed")            }        }), call_with_cleanup(map_impl, environment(), .type,             .progress, n, names, i), .f(.x[[i]], ...), withCallingHandlers(data_reference_topic(topic,             pkg, examples_env = examples_env, run_dont_run = run_dont_run),             error = function(err) {                cli::cli_abort("Failed to parse Rd in {.file {topic$file_in}}",                   parent = err, call = quote(build_reference()))            }), data_reference_topic(topic, pkg, examples_env = examples_env,             run_dont_run = run_dont_run), run_examples(tags$tag_examples[[1]],             env = if (is.null(examples_env)) NULL else new.env(parent = examples_env),             topic = tools::file_path_sans_ext(topic$file_in),             run_dont_run = run_dont_run), highlight_examples(code,             topic, env = env), downlit::evaluate_and_highlight(code,             fig_save = fig_save_topic, env = eval_env, output_handler = handler),         evaluate::evaluate(code, child_env(env), new_device = TRUE,             output_handler = output_handler), withRestarts(with_handlers({            for (expr in tle$exprs) {                ev <- withVisible(eval(expr, envir))                watcher$capture_plot_and_output()                watcher$print_value(ev$value, ev$visible, envir)            }            TRUE        }, handlers), eval_continue = function() TRUE, eval_stop = function() FALSE),         withRestartList(expr, restarts), withOneRestart(withRestartList(expr,             restarts[-nr]), restarts[[nr]]), doWithOneRestart(return(expr),             restart), withRestartList(expr, restarts[-nr]), withOneRestart(expr,             restarts[[1L]]), doWithOneRestart(return(expr), restart),         with_handlers({            for (expr in tle$exprs) {                ev <- withVisible(eval(expr, envir))                watcher$capture_plot_and_output()                watcher$print_value(ev$value, ev$visible, envir)            }            TRUE        }, handlers), eval(call), eval(call), withCallingHandlers(code,             message = `<fn>`, warning = `<fn>`, error = `<fn>`),         withVisible(eval(expr, envir)), eval(expr, envir), eval(expr,             envir), terra::plot(read_ihydro(weights, "iFLS")),         read_ihydro(weights, "iFLS"), .check_ihydro(ihydro),         cli::cli_abort("{.arg {arg}} must be of class {.cls ihydro}."),         rlang::abort(message, ..., call = call, use_cli_format = TRUE,             .frame = .frame)), parent = c(0L, 1L, 2L, 3L, 4L,     5L, 4L, 7L, 8L, 9L, 8L, 8L, 12L, 12L, 14L, 15L, 16L, 17L,     18L, 19L, 20L, 21L, 20L, 23L, 24L, 18L, 26L, 27L, 26L, 18L,     18L, 31L, 32L, 32L, 34L, 35L, 36L), visible = c(TRUE, TRUE,     TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,     TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,     TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE,     TRUE, TRUE, TRUE, FALSE, FALSE), namespace = c("pkgdown",     "pkgdown", "pkgdown", "pkgdown", "pkgdown", "base", "purrr",     "purrr", "purrr", "base", "purrr", "pkgdown", "base", "pkgdown",     "pkgdown", "pkgdown", "downlit", "evaluate", "base", "base",     "base", "base", "base", "base", "base", "evaluate", "base",     "base", "base", "base", "base", "base", "terra", "ihydro",     "ihydro", "cli", "rlang"), scope = c("::", "::", ":::", "::",     ":::", "::", "::", ":::", ":::", "::", ":::", "local", "::",     ":::", ":::", ":::", "::", "::", "::", "local", "local",     "local", "local", "local", "local", ":::", "::", "::", "::",     "::", "::", "::", "::", "::", ":::", "::", "::"), error_frame = c(FALSE,     FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,     FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,     FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE,     FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE    )), row.names = c(NA, -37L), version = 2L, class = c("rlang_trace",     "rlib_trace", "tbl", "data.frame")), parent = NULL, rlang = list(        inherit = TRUE), call = .check_ihydro(ihydro), use_cli_format = TRUE), class = c("rlang_error", "error", "condition"))): error in evaluating the argument 'x' in selecting a method for function 'plot': `ihydro` must be of class <ihydro>.

# The outlet-targeted weights of a target are in the raster of its group
targets <- read_ihydro(weights, "weight_targets")
#> Error in .check_ihydro(ihydro): `ihydro` must be of class <ihydro>.
targets
#> Error: object 'targets' not found
terra::plot(read_ihydro(weights, paste0("iFLO_unn_group", targets$unn_group[1])))
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'x' in selecting a method for function 'plot': object 'targets' not found
# }
```
