# ihydro: issues found in a full-size run, with proposed fixes (2026-11-27)

Repository <https://github.com/p-schaefer/ihydro>, `main` at 14d3232;
line numbers refer to that commit. (`dev` dates from 2022 and is 136
commits behind `main`, so it is not considered.) Each numbered section
can be pasted as a GitHub issue.

Found while running ihydro on four work units of 9–17 million DEM cells
and about 10,000 links each. Environment: R 4.5.1, Windows 11, terra
1.9.55, exactextractr 0.10.1, `future::plan(multisession)`.

| \# | Issue | Effect |
|----|----|----|
| 1 | [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md): lumped medians and quantiles attached to the wrong links | Silently wrong values whenever a task holds more than one link (any run with 2+ workers by default) |
| 2 | [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md): layers not on the DEM grid when the DEM has all-NA edge rows or columns | [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md) stops with `[rast] extents do not match`, after building the weight layers |
| 3 | Four functions change terra and whitebox options and do not restore them | Later terra calls in the session fail once `temp_dir` is deleted |
| 4 | Lumped medians and quantiles of layers with few distinct values are interpolated | Values that occur nowhere in the catchment, largely independent of area shares |
| 5 | [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md): one contiguous chunk per worker, one write at the end | Speed-up capped at about 3.3× on 8 workers; a crash loses all finished catchments |

------------------------------------------------------------------------

## 1. `fasttrib_points()`: lumped medians/quantiles are assigned to the wrong links

**What happens.** In a 67-link test network, `LDI_lumped_median` was
correct for 67 of 67 links with 1 worker but for only 3 of 67 with 2
workers; the other 64 links carried another link’s value. All other
statistics (85 of 87 columns) were identical between the two runs.

**Cause** (`R/fasttrib_points.R`): - Lines 1119–1123
(`.extract_planner()`): the `ws_lump` tasks sort the links by
`USChnLn_To` and split them round-robin over `n_jobs`. `n_jobs` comes
from `n_batches`, which defaults to `ceiling(n_subbasins / n_cores)`
(line 365; capped at 1051). So a task holds one link on 1 worker and
about `n_cores` links otherwise. - Line 635 (extraction worker):
`sf::read_sf(input_file, query = .build_sql_in(catch_source, "link_id", unique(link_id)))`.
SQLite returns the rows of `WHERE link_id IN (...)` in its own order,
not in the order of `link_id`. - Line 643: `exact_extract()` returns one
row per polygon, in that order. - Line 656:
`tibble(link_id_otarget = link_id, ...)` is then attached to those rows
by position (`bind_cols()`, line 744).

**Evidence.** I rebuilt the planner’s task split and paired each task’s
query result with its requested IDs by position. That reproduces
ihydro’s output for 67 of 67 links, under 1 worker and under 2.

**Proposed fix.** Attach each result to the polygon it was computed from
(line 656):

``` r

sub_tbl <- tibble::tibble(
  link_id_otarget = as.character(subbasins$link_id),   # rows as returned by the query
  subbasin_link_id = NA_character_
)
```

This covers quantiles too, since they use the same tasks. It also
handles links missing from `Catchment_poly`, which currently make
`bind_cols()` fail or misalign.

**Test.** Under `plan(multisession, workers = 2)`, run
`fasttrib_points(..., weighting_scheme = "lumped", loi_numeric_stats = "median")`.
The result should equal
`exactextractr::exact_extract(loi, Catchment_poly, "median")` matched by
`link_id`, for 1 and 2+ workers and several `n_batches`.

------------------------------------------------------------------------

## 2. `process_loi()`: layers are not on the DEM grid when the DEM has NA margins

**What happens.** Suppose `dem_final` has rows or columns at its edge
that are entirely NA, e.g. open water or a provincial border. Then
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
stops at “Extracting attributes for each subbasin” with
`[rast] extents do not match`. This comes after it has built the
inverse-distance layers (12 min on a 4,421 × 3,791 DEM). In three of our
four units the LOI layers were 2 to 37 rows or columns smaller than the
DEM.

**Cause:** - `R/process_loi.R` 209–211: with `clip_region = NULL`, the
clip region is the DEM’s non-NA cells,
`terra::as.polygons(terra::clamp(dem, 1, 1))`. - `R/process_loi.R`
459–472 (`.process_single_loi_worker()`):
`process_input(align_to = "dem_final.tif", clip_region = "clip_region.shp")`. -
`R/process_input.R` 200–224:
`terra::crop(output, cr, snap = snap, mask = TRUE)` crops to the
bounding box of the clip region. So each layer ends at the bounding box
of the DEM’s data cells, not at the DEM grid. - `R/fasttrib_points.R`
404 and 413–415: `terra::rast(list(loi_rasts, iDW_rasts))` requires
equal extents.

**Proposed fix**, both parts:

1.  Write LOI layers on the DEM grid. In `.process_single_loi_worker()`,
    directly after `process_input()`:

``` r

dem <- terra::rast(file.path(temp_dir, "dem_final.tif"))
output <- terra::crop(terra::extend(output, dem), dem)   # cells outside the clip region stay NA
```

The crop and mask to the clip region are unchanged; only the extent is
restored. The grids already share CRS, origin and resolution after
`align_to`.

2.  In
    [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md),
    check the LOI grid against `dem_final` before preparing the weights,
    so a mismatch fails in seconds:

- If only the extent differs (same CRS, resolution and origin), extend
  and crop the LOI layers to the DEM. Write them to a temporary GeoTIFF
  before
  [`terra::wrap()`](https://rspatial.github.io/terra/reference/wrap.html),
  so the workers get a file and not the values.
- Otherwise abort with a clear message.

This keeps LOI files made by the current version usable.

**Workaround in use.** Pass `clip_region` = the DEM extent as a polygon,
and mask each input layer to the DEM’s non-NA cells beforehand. On the
shared extent the values are identical to the default output (18 layers
compared).

------------------------------------------------------------------------

## 3. terra and whitebox options are changed and not restored

**What happens.** After
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
`generate_subbasins()`, `attrib_streamline()` or
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md),
two global options still point to the function’s `temp_dir`: terra’s
`tempdir` and whitebox’s `wd`. - If the caller then deletes `temp_dir`,
as one does with a per-call temporary folder, the next terra operation
that writes a temporary file fails. Example,
[`terra::vrt()`](https://rspatial.github.io/terra/reference/vrt.html) of
two tiles:
`[rast] cannot open this file as a SpatRaster: <temp_dir>/spat_xxx.vrt`. -
If the caller keeps `temp_dir` and passes it to another ihydro call,
`clean_temp_files()` (`R/process_flowdir.R` 675–678) deletes files that
terra objects in the session may still be using.

**Where.** -
`terra::terraOptions(verbose = verbose > 3, tempdir = temp_dir)`:
`process_flowdir.R` 188, `generate_subbasins.R` 29,
`attrib_streamline.R` 69, `process_loi.R` 186. -
`whitebox::wbt_options(wd = temp_dir, ...)`: `process_flowdir.R` 182,
`generate_subbasins.R` 24, `attrib_streamline.R` 63, `process_loi.R`
181. -
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
(259–274), `process_input()` (27–34) and
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
(367–385) already save and restore these options.

**Proposed fix.** Use the existing pattern in the four functions, before
the options are set:

``` r

old_terra_opts <- terra::terraOptions(print = FALSE)
on.exit(.restore_terra_options(old_terra_opts), add = TRUE)
wbt_opt_orig <- whitebox::wbt_options()
names(wbt_opt_orig) <- gsub("^whitebox\\.", "", names(wbt_opt_orig))
on.exit(do.call(whitebox::wbt_options, wbt_opt_orig), add = TRUE)
```

**Test.** After each of the four functions, including after an error,
`terra::terraOptions(print = FALSE)$tempdir` and
[`whitebox::wbt_options()`](https://whiteboxr.gishub.org/reference/wbt_init.html)
should equal their values before the call.

------------------------------------------------------------------------

## 4. Lumped medians/quantiles of layers with few distinct values are interpolated

**What happens.** `exact_extract(..., fun = "median")`
(`fasttrib_points.R` 643) returns a weighted quantile that interpolates
between the distinct cell values. For layers with only a few values,
such as an LDI layer with 7 levels, the result is mostly a value that
occurs nowhere in the catchment, and it hardly depends on how much area
each value covers.

Example, exactextractr 0.10.1, one polygon over 60 cells of 0 and 40
cells of 100: - median of the cells: 0; - `exact_extract` median: 50; -
`exact_extract` 0.25 quantile: 25.

In the test network the 67 lumped LDI medians were all different
(0.93–49.4), while the cell median was 25 for most links.

**Proposed fix**, either of: - Document that `*_lumped_median` and
`*_lumped_quantile` are exactextractr’s interpolated weighted
quantiles. - Compute a type-1 (inverse-CDF) weighted quantile, which
always returns a value that occurs in the catchment:
`r wq1 <- function(values, coverage_fraction, p = 0.5) { ok <- !is.na(values); v <- values[ok]; w <- coverage_fraction[ok] if (!length(v)) return(NA_real_) o <- order(v); v[o][which(cumsum(w[o]) >= p * sum(w))[1]] } exactextractr::exact_extract(all_rasts, subbasins, fun = wq1, stack_apply = TRUE)`
An R summary function is slower than the built-in one, so it could be
limited to layers with few distinct values.

------------------------------------------------------------------------

## 5. `get_catchment()`: no load balancing and no incremental writes

**What happens:** - **No load balancing.**
`furrr::future_pmap(..., .options = furrr_options(scheduling = 1L))`
(`R/get_catchment.R` 125–131) gives each worker one contiguous chunk of
the targets, in table order. A link’s cost grows with its number of
upstream subbasins, which differs by orders of magnitude between links.
In two of our units, the largest of 8 default chunks holds 29–31% of the
work (ideal 12.5%), so 8 workers give at most 3.2–3.5× (taking cost as
proportional to the upstream-subbasin count). - **One write at the
end.** All polygons are held in memory and written once
(`sf::write_sf(append = TRUE)`, 158–165). A crash or kill after hours
loses every finished catchment, although the function already skips
cached links on a re-run. - **Expensive cache check.** Line 77 reads all
of `Catchment_poly`, with geometry, only to list the cached IDs.
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
calls
[`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
for all links at its start (line 349), so this full read happens on
every call.

**Proposed fix:** - Sort the remaining links by cost, largest first; the
counts come from `us_flowpaths`. Then use dynamic scheduling
(`scheduling = Inf`, or a `chunk_size` of a few dozen links). - Process
the links in batches and append each batch to `Catchment_poly` when it
finishes, so a re-run resumes where it stopped. - Read the cached IDs
with `SELECT link_id FROM Catchment_poly`.

**Workaround in use.** `catchments_parallel()` in
`publication/scripts/04_hydrology_ihydro.R`: - links sorted by cost and
split into 8 batches; - one `get_catchment(link_id = batch)` call per
batch, under `plan(multisession, workers = 8)`, followed by one call for
any links still missing.

w08 (10,606 links, 1.2 million upstream subbasins) took 17 min. The
polygons were identical to those of a single sequential call on a test
network.
