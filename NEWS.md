# ihydro 0.0.4

## Breaking changes

* Outlet-targeted weights (`iFLO`, `HAiFLO`) from `prep_weights()` change for
  most catchments, and weight files made by 0.0.3 and earlier should be rebuilt:
  * `iFLO` is now the inverse flow distance to each target's outlet. Before,
    the distance was taken relative to a catchment minimum that usually came
    from a cell just outside the catchment, so distances were too long.
  * `HAiFLO` is now `iFLO * (dem_accum_d8 + 1)` with the outlet cell set to
    `NA`, as `HAiFLS` and as in hydroweight. Before, it used `dem_accum_d8`
    and kept the outlet.
* All four weighting layers (`iFLS`, `HAiFLS`, `iFLO`, `HAiFLO`) now equal those
  of `hydroweight::hydroweight()` (tested in
  `tests/testthat/test-hydroweight-comparison.R`).
* `fasttrib_points()`:
  * Distance-weighted means and SDs of numeric layers are now the weighted
    statistics over all catchment cells. Before, subbasins were pooled by cell
    count instead of by weight (an operator-precedence error).
  * Distance-weighted SDs and variances follow `distwtd_sd` of
    `hydroweight::hydroweight_attributes()`:
    `sqrt(sum(w (x - mu)^2) / (sum(w) (M - 1) / M))`, with `M` the number of
    cells with a non-zero weight. A layer that is constant in a catchment now
    has SD 0 instead of `NA`.
  * Lumped SDs are now exact sample SDs; before, they were slightly inflated
    (by about 1 / (2 n) per subbasin).
* `get_catchment()` returns one `MULTIPOLYGON` per link: the exact union of the
  link's upstream subbasins. Before, polygons were buffered by +/- 0.1 m and
  had holes filled. This left slivers in outside cells and added pockets that
  drain elsewhere. `Catchment_poly` caches made by older versions are rebuilt
  automatically.

## Performance and storage

* `fasttrib_points()` sums cell values per subbasin with grouped sums and adds
  them over each target's upstream subbasins, instead of looping in R over
  every (layer, weight) pair of every subbasin. Catchment polygons are only
  built when lumped medians or quantiles are requested.
* `prep_weights()` computes outlet weights from subbasins, one unnested group
  at a time on the group's extent, and writes each group as soon as it is
  done. This removes the per-group full-extent temporary rasters and the
  catchment polygons from that step.
* Catchment polygons are about 17x smaller.
* `Subbasins_poly`, `Catchment_poly` and `stream_links` are indexed on
  `link_id`.

## Other changes

* `ihydro_to_ssn()`:
  * Validated against the SSNbler workflow run step by step (identical edges,
    sites, distance matrices and SSN2 model fits;
    `tests/testthat/test-ihydro_to_ssn.R`).
  * Works with only `obs` or only `pred` sites.
  * New `ssn_path` argument.
  * `lsn_path` defaults to a new temporary directory.
  * The SSN object is checked with `SSNbler::ssn_check()` (a warning if it is
    not valid), instead of the check `ssn_assemble()` skips when
    `verbose = FALSE`.
  * Fuller documentation, with an example.
* `generate_vectors()`: splitting subbasins at sampling points no longer
  depends on the whitebox working directory inside parallel workers. With
  `plan(multisession)` it could fail with "filename is empty".

* Functions remove the temporary folders they create, also when they fail,
  and no longer delete a `temp_dir` passed in by the user.
* `sfheaders` is no longer needed; `Hmisc` moved to Suggests; `hydroweight`
  added to Suggests (for the comparison tests).

# ihydro 0.0.3

* Lumped medians and quantiles are attached to the right links when a task
  holds several links.
* `process_loi()` writes layers on the DEM grid when the DEM has `NA` margins.
* terra and whitebox options are restored after every function.
* `get_catchment()` balances work across workers and writes finished batches
  as it goes.
