# ihydro 0.1.2

## Breaking changes

* Pairwise distances from `generate_pdist()` (also run by `trace_flowpaths()`
  and `process_hydrology()` with `pwise_dist = TRUE`) are now point-to-point
  in-stream distances. **They change for every pair, so results from earlier
  versions are not comparable.**
  * Before, path lengths were sums of whole links, the origin and destination
    links included, so a link paired with itself had its own length instead
    of 0.
  * Flow-unconnected distances (`undirected_path_length` in
    `funcon_pwise_dist`) also counted the junction link twice: the first link
    below the confluence where the two branches meet, which the in-stream path
    between them never runs along. These pairs change the most.
  * Each link is now represented by one point, set with the new `position`
    argument (`pwise_position` in `trace_flowpaths()` and
    `process_hydrology()`):
    * `"site_outlet"` (default): links that end at a sampling point (those
      with a decimal `link_id`, e.g. `10.1`) are measured from the sampling
      point, other links from their midpoint. Distances between sampling
      points are then exact, as in SSN models.
    * `"midpoint"`: every link from half way along it.
    * `"outlet"`: every link from its outlet (pour point).

    For flow-connected pairs the distance runs from the origin's point down
    to the destination's point. For flow-unconnected pairs it is the sum of
    the lengths from each point down to the confluence where they meet. A link
    with itself is 0 apart.
  * The distances are taken from the `ds_flowpaths` paths, and no longer from
    ordering links by `USChnLn_Fr`.
  * `prop_shared_catchment` and `prop_shared_logcatchment` are unchanged,
    except for zero-length links paired with themselves. Those were 0 and
    are now 1, like every other link paired with itself.

# ihydro 0.1.1

## Breaking changes

* Trimming DEM streams to `burn_streams` (`stream_keep_thresh`) could remove a
  stretch between two kept ones. The kept part above such a gap ended without
  a downstream link, so catchments of the links below it missed that area
  (on the example data, 12 of 1,179 links missed more than half). Such links
  are now reconnected by default, which changes the topology, catchments and
  attributes of networks trimmed with `stream_keep_thresh`. The repair is
  chosen with `process_hydrology(stream_keep_connect = )`:
  * `"reconnect"` (default; `generate_vectors(reconnect_gaps = TRUE)`): keep
    the trimmed network and point each link that ends at a gap to the link its
    D8 flow path reaches. Only the topology is repaired: stream lines,
    raster-derived attributes (stream orders, `USChnLn_Fr`, `USChnLn_To`) and
    distances along the network still have the gaps.
  * `"fill"` (`process_flowdir(stream_keep_fill = TRUE)`): also keep the D8
    flow path downstream of every kept stream cell, so gaps cannot occur. The
    network gains the gap stretches as links.
  * `"none"`: the previous behaviour; `generate_vectors()` now warns about
    links that end at a gap.

  Networks built without `stream_keep_thresh` have no gaps and are not
  changed.

## Bug fixes

* `process_flowdir()` with `stream_keep_thresh`:
  * `dem_streams_d8_sub` is now a subset of `dem_streams_d8`. Re-rasterising
    the kept lines marked a few cells beside the D8 network, which formed
    stray one- or two-cell links.
  * Each DEM stream line was snapped to the sample points of all lines, not
    only its own (a vectorised `st_snap()`). This took time quadratic in the
    network size and could move vertices onto neighbouring lines' points.
  * The overlap of DEM stream pieces with the burn lines no longer unions all
    burn-line buffers into one polygon; each piece is intersected only with the
    buffers it touches, split over the future workers. The overlaps are the
    same.
  * The `future_map2()` that splits the stream lines sets `seed = NULL`, so
    multisession workers no longer warn about random numbers.
* `fasttrib_points()` accepts `mem_fraction` of exactly 0.1 and 0.9, as its
  message says, and its documentation no longer says that larger values only
  give a warning.

# ihydro 0.1.0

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
