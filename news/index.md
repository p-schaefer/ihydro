# Changelog

## ihydro 0.2.3

### New features

- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  warn when the DEM has NoData regions enclosed by cells with elevation
  (a lake without elevation, a gap in the data). Such a region is an
  edge of the DEM: a channel beside it can drain into it, and the
  streams above it are not connected to the streams below it. The
  warning (class `ihydro_enclosed_nodata`) gives the number of regions,
  their cells and where the largest are, and `flowdir_settings` records
  them (`nodata_enclosed_regions`, `nodata_enclosed_cells`). The DEM is
  not changed.
- GeoPackages store more of how their layers were made (see “How the
  layers were made” in
  [`?ihydro_layers`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)):
  - the new table `ihydro_versions` has the versions of ihydro and
    WhiteboxTools that ran each step;
  - the new table `pdist_settings` has the `position` and
    `pwise_all_links` the pairwise distances were computed with;
  - `flowdir_settings` also has `min_length`, the trimming settings
    (`stream_keep_thresh`, `chunk_size`, `stream_keep_burnbuff` and
    `stream_keep_dembuff`), and the name of the `burn_streams` file,
    without its folder.

### Changes in behaviour

- [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  stops when `iDW_file` was made from another network than `input`.
  After a network was rebuilt with other settings, the iFLS and HAiFLS
  weights made before were used without a message. It also stops for the
  iFLO and HAiFLO weights of a sampling point that was moved after they
  were made.
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  stores what this check needs; weight files made by earlier versions do
  not have it, and are used as before.

- Trimming the streams to mapped streams is no longer deprecated, and
  stays in the package. `stream_keep_thresh`, `chunk_size`,
  `stream_keep_burnbuff` and `stream_keep_dembuff` are named arguments
  of
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  again, and no longer give a warning. The results are unchanged.
  `stream_heads = "burn_streams"` remains the other way to give the
  network the extent of the mapped streams; the two cannot be combined.

### Dependencies

- SSNbler moves from Imports to Suggests: only
  [`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
  needs it, and it asks for it when it is missing.
- nngeo and magrittr are no longer needed. Sites snap to the nearest
  stream cell with
  [`sf::st_nearest_feature()`](https://r-spatial.github.io/sf/reference/st_nearest_feature.html)
  (same results; much faster with longitude/latitude coordinates).

### Bug fixes

- [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  stores the code of `inv_function` in `weight_meta`. For a function
  that was given by its name, it stored the name only, and the weight
  file did not say how the weights were computed.

- The groups of non-overlapping catchments (`unn_group` in the table
  `unnest_catchment`, and in the names of the iFLO and HAiFLO weight
  layers, `<scheme>_unn_group<id>`) get IDs made from their links in
  place of random ones. Rerunning
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  or
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  gives the same IDs, with any number of workers, and these functions no
  longer change the user’s random number stream. Weight files made
  before stay valid with the network files they were made with.

- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  runs WhiteboxTools’ FillDepressions and BreachDepressionsLeastCost
  again (up to 50 times) when they stop with “Error unwrapping ‘output’”
  before writing their result. They take back the DEM from their threads
  without waiting for the threads to end, so whether they fail is a
  matter of timing; it happened often on macOS, most of all for
  FillDepressions after breaching, when there are few pits left. A
  failed run stops early, so retrying costs little. The results are
  unchanged.

- [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  with `points` is much faster: the subbasins of the links split at
  sampling points come from one run of
  [`whitebox::wbt_watershed()`](https://whiteboxr.gishub.org/reference/wbt_watershed.html)
  over the whole network, in place of one run of
  [`whitebox::wbt_unnest_basins()`](https://whiteboxr.gishub.org/reference/wbt_unnest_basins.html)
  per split link (about 0.65 s per point before). The subbasins are
  unchanged.

- [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  take `extra_attr = character(0)` for none of the optional attributes
  (it stopped with “‘arg’ must be of length \>= 1”); `NULL` now means
  the same, not `"link_slope"`.
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  no longer needs `USChnLn_To`: without it, it orders the targets by the
  length of the farthest channel upstream.

- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  with `depression_corr = "breach"` no longer stop with “The conditioned
  DEM does not have the NA cells of `dem`” when the DEM has a cell with
  NoData all around it (a sliver at the edge of a masked DEM).
  [`whitebox::wbt_breach_depressions()`](https://whiteboxr.gishub.org/reference/wbt_breach_depressions.html)
  gave such a cell the elevation `Inf`; it now keeps its elevation.

## ihydro 0.2.2

### New features

- [`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
  reports the problems of a mapped stream layer before it is used: ends
  that nearly touch another line (gaps), ends that lie on a line that is
  not split there, crossings, duplicates, loops (braided channels),
  separate parts, and lines digitized against the direction of the
  others.
- [`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
  compares the derived stream network with the mapped streams: the share
  of each that lies within a tolerance of the other, the offset between
  them, the stretches that do not match, and how much the DEM was
  changed by the burn and the depression correction.
- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  have a choice of stream burns, `burn_method`:
  - `"carve"`, the new default, lowers only the cells on the mapped
    streams, each as far as it needs to be: to just below the ground
    next to it and the stream cells upstream of it. The DEM then falls
    all the way along the mapped streams, through road embankments and
    where a stream was mapped beside its channel. There is no depth or
    distance to set, and the direction the lines were digitized in is
    not used;
  - `"slope"` first lowers the ground within `burn_slope_dist` of a
    mapped stream, by `burn_slope_depth` at the stream and less with
    distance from it (`burn_slope_shape`), and then carves. Its width
    and depth are estimated from the DEM and the mapped streams when
    they are not given;
  - `"trench"` is the burn of earlier versions, with `burn_depth`;
  - `"none"` does not burn, and uses `burn_streams` only for the stream
    heads.
- Streams can start at given stream heads instead of at a flow
  accumulation `threshold`: `stream_heads = "burn_streams"` traces the
  flow paths from the upstream ends of the mapped streams, and a layer
  of points gives the heads directly. `threshold` is then not needed.
  With `burn_streams`, the traced stream cells farther than
  `virtual_dist` from every mapped stream are flagged as virtual
  streams.
- `depression_corr = "breach_least_cost"` breaches depressions along the
  path that changes the DEM least
  ([`whitebox::wbt_breach_depressions_least_cost()`](https://whiteboxr.gishub.org/reference/wbt_breach_depressions_least_cost.html),
  with `breach_dist`), and fills those it cannot breach.
- The settings of
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
  including the estimated ones, are stored in the new table
  `flowdir_settings`.

### Changes in behaviour

- **`burn_streams` without `burn_depth` is now carved or given the
  sloped burn.** `burn_streams` alone used to be an error, and is now
  carved. A call with `burn_slope_depth` and `burn_slope_dist` only used
  to apply a linear slope and smooth the DEM; it now applies the sloped
  burn with `burn_slope_shape = 2`, carves, and does not smooth. Calls
  with `burn_depth` are not affected; add `burn_method = "trench"` to
  the others to burn as before.
- After carving or a sloped burn, the default of `depression_corr` is
  `"breach"`. It remains `"fill"` otherwise, and a `depression_corr`
  that is given is used as it is.
- A depression correction that WhiteboxTools cannot write is now an
  error. It used to go unnoticed, and the flow directions were then
  derived from the uncorrected DEM.

### Deprecated

- Trimming the streams to mapped streams (`stream_keep_thresh`,
  `chunk_size`, `stream_keep_burnbuff` and `stream_keep_dembuff`) is
  deprecated in favour of `stream_heads = "burn_streams"`. The four
  arguments are no longer named arguments of
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md);
  they are accepted in `...`, with a warning, and work as before.

## ihydro 0.2.1

### Bug fixes

- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  gave wrong results for a large DEM with `NA` cells, such as a DEM
  masked to a study area. The `NA` cells were handed to WhiteboxTools as
  NaN with no NoData value, and were treated as terrain: `dem_final` had
  infinite and very large negative elevations (depressions were breached
  towards the `NA` cells), flow directions and flow accumulation covered
  the whole rectangle of the DEM, and streams, subbasins and catchments
  were derived from them. Depression breaching could also take many
  hours. This happened when the DEM was read from a file by terra and
  not held in memory, which is the case for any large raster; small DEMs
  were not affected. **Rebuild networks made from such a DEM**: in an
  affected GeoPackage, `dem_final` has values where `dem_raw` is `NA`.

  Every raster passed to WhiteboxTools is now written with an explicit
  NoData value (in
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md),
  `generate_subbasins()`, `attrib_streamline()` and
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)).

- [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  (with `"iFLO"` or `"HAiFLO"`) stopped with
  `only 0's may be mixed with negative subscripts` on a large DEM, and
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  read the same raster: the cells outside the subbasins were stored
  without a NoData value and read back as a subbasin.

- GDAL no longer reports `Field format '' not supported` when it lists
  the layers of a network GeoPackage
  ([`sf::st_layers()`](https://r-spatial.github.io/sf/reference/st_layers.html),
  QGIS). The tables `us_flowpaths`, `fcon_pwise_dist` and
  `funcon_pwise_dist` had columns with no declared type; they are now
  text and real. The values are the same, and files made by earlier
  versions remain usable.

- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  now stops with an error if the conditioned DEM does not have the same
  `NA` cells as the input DEM, instead of writing a network derived from
  it.

## ihydro 0.2.0

In short:

- Stream networks trimmed to mapped streams (`stream_keep_thresh`) are
  now always connected, by virtual streams, and are trimmed as
  documented. **Rebuild trimmed networks.**
- `burn_depth` is applied as given, which changes networks burned with a
  depth that is not a multiple of 3.
- Other networks change in smaller ways, listed below: links split at
  sampling points have their own lengths, and the vector layers are
  stored a little differently (the wording of the CRS, the order of
  polygon vertices).
- New: [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  and [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  for `ihydro` objects, and tools for spatial autocorrelation:
  [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md),
  [`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md),
  [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
  and
  [`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md).
- Many bug fixes, help pages in one layout, and a documentation website.

### Breaking changes

- Networks trimmed to mapped streams (`stream_keep_thresh`) are now
  always connected, by **virtual streams**. Where a stretch is trimmed
  away below a kept one,
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  keeps the D8 flow path downstream of the kept stream, down to the next
  kept stream or to the edge of the DEM. Flow direction, flow
  accumulation and catchments are those of the DEM, and links, stream
  orders, lengths, in-stream distances and SSN objects are computed on
  the connected network. The virtual streams are flagged:
  `dem_streams_d8_virtual` (raster), `virtual` in `stream_points_attr`,
  `virt_lngth` in `stream_links_attr` (the virtual length of each link)
  and the new line layer `stream_lines_virtual`. Sampling points are not
  snapped to virtual stream cells.

  This replaces the three treatments of 0.1.1. The arguments
  `stream_keep_connect`
  ([`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)),
  `stream_keep_fill`
  ([`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md))
  and `reconnect_gaps`
  ([`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md))
  are removed. The result is the network of
  `stream_keep_connect = "fill"`, with the added stretches flagged.
  `"reconnect"`, the default of 0.1.1 and 0.1.2, repaired only the
  topology: on the example data, 5 of the 6 links below a gap had
  Strahler order 1, upstream channel lengths stopped at the gaps, and
  in-stream distances left the gaps out (30 to 630 m). **Rebuild
  networks trimmed with `stream_keep_thresh`.**
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  warns when a network trimmed by an earlier version has gaps. Networks
  built without `stream_keep_thresh` are not changed.

- `burn_depth` is applied as given. It was rounded up to a multiple of 3
  (the burn is made in three steps, each of `ceiling(burn_depth / 3)`),
  so depths of 4, 5 and 6 all burned 6, and 0.5 burned 3. **Networks
  built with a `burn_depth` that is not a multiple of 3 change**: the
  streams are burned less deeply than before (5 instead of 6 for
  `burn_depth = 5`), which can move the DEM-derived streams where the
  burn no longer outweighs the terrain. To reproduce an earlier network,
  use the depth it was actually burned with (`burn_depth = 6` for 4, 5
  or 6).

- `stream_keep_thresh` kept stream pieces it should have dropped, and
  dropped a few it should have kept, so trimmed networks change:

  - a link without any piece above the threshold was not dropped: all of
    its pieces that touched the `burn_streams` buffer were kept. These
    were mostly the last stretch of unmapped tributaries where they join
    a mapped stream, which kept the confluence, so the mapped stream
    stayed split into two links there (78 such links on the example
    data);
  - the first kept piece of a link was found by its position among the
    pieces that touch the buffer, not among all pieces of the link,
    which could keep pieces above it;
  - a piece below the first kept one that touched no buffer was dropped,
    leaving a hole in the link.

  A link is now trimmed from its upstream end up to the first piece
  whose overlap exceeds the threshold, that piece and everything below
  it are kept, and links without such a piece are dropped, as
  documented. Where a trimmed tributary leaves no confluence, the links
  above and below it are one link, whose subbasin includes the
  tributary’s area.

- `stream_keep_thresh`: the links are cut into pieces on the stream
  cells themselves, so **trimmed networks change a little once more**:

  - a link is cut into pieces of equal length, as close to `chunk_size`
    as its length allows. Before, the first and the last piece of a link
    were half as long as the others (125 m with the default `chunk_size`
    of 250), so trimming started from a different place on the link;
  - the overlap of a piece is measured on the line through the centres
    of its cells. Before, the stream lines were cut by snapping them to
    points placed along them, which moved vertices by up to a few meters
    (up to a cell width with a small `chunk_size`);
  - the kept cells are the cells of the kept pieces. Before, the kept
    pieces were turned back into cells by rasterising their lines, which
    could mark cells beside the network and cells of dropped links.

  On the example data (1,223 links, threshold 100, one process), the
  networks before and after this change share 99% of their stream cells;
  they differ in stretches of at most 6 cells where the pieces now begin
  and end elsewhere, and the trimmed network has 1,052 links where it
  had 1,090.

  Trimming is also much faster. Cutting the links takes well under a
  second where it took from half a minute (`chunk_size = 250`) to
  several minutes (`chunk_size = 10`), and the overlaps of the pieces,
  which took two minutes, are computed in about five seconds: pieces are
  intersected with the mapped streams in groups of neighbours instead of
  one at a time (the overlaps agree to within 2e-9, and the same pieces
  are kept).

- Links split at sampling points by
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  (those with a decimal `link_id` and the link below them) all carried
  the length of the whole original link in `link_lngth`, in
  `stream_links_attr` and `stream_points_attr`. Each piece now has its
  own length (the pieces add up to the original link).
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  sums `link_lngth`, so **pairwise distances involving a split link
  change; on the example data every distance between sampling sites was
  too long** (median +28% for flow-connected and +32% for
  flow-unconnected pairs, up to +240%). Rebuild networks with sampling
  points, or at least rerun
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  and
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)/[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md).

- The vector layers of the network (`stream_links`, `stream_lines`,
  `stream_points`, `Subbasins_poly`, `snapped_points`,
  `original_points`) are written to the GeoPackage directly. They used
  to be written to a shapefile first and copied from there, which left
  two marks on them. Coordinates, areas and attributes are unchanged;
  code that compares the text of a CRS, or geometries byte for byte,
  will see the difference:

  - the CRS of these layers, and of the catchments made from them, was
    stored under the description the shapefile driver gives it (for the
    example data, `Lambert_Conformal_Conic` in place of
    `Lambert Conformal Conic`). All layers of a GeoPackage, vector and
    raster, now carry the CRS of the DEM in the same words;
  - the outer rings of the subbasin polygons now run counter-clockwise
    (the shapefile format has them clockwise), and the vertices of the
    catchments made from them come in a different order.

  Columns of the sampling points with names longer than 10 characters
  now keep their names in `snapped_points` and `original_points`. A site
  ID column called `station_identifier` was stored there as `sttn_dn`,
  while `stream_links_attr` and `site_id_col` had the full name.

### New features

- [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md)
  turns the pairwise tables of
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  into square matrices between reaches, one for each stream network
  (reaches of different networks have no distance along the streams):
  the distance along the streams, between flow-connected reaches only,
  or in a straight line, the catchment they do not share, or a tail-up
  dissimilarity that combines distance and shared catchment. The reaches
  are the sampled ones by default, or any, or all.
  [`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md)
  puts the matrices in one, with a value of your choice between
  networks. The articles use them to group neighbouring sites for
  spatial cross-validation, in place of the tables they pivoted by hand
  (which gave unconnected sites a distance of 0, and left out sites with
  nothing downstream).
- [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
  summarises a response at the reaches near each reach: the mean at the
  other reaches, weighted by a kernel that falls with distance, to use
  as a predictor that accounts for spatial autocorrelation. Distance is
  along the streams or in a straight line (`distance`), the neighbours
  can be limited to flow-connected reaches (`flow_connected`) and to
  those upstream or downstream (`direction`), a reach’s own observations
  are left out, and the value is shrunk towards the overall mean where
  there is little nearby. The observations and the reaches it is
  computed for are separate arguments, so held-out sites can get a value
  from the training sites only.
- [`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
  does the same as a step of a tidymodels recipe: it takes its
  observations from the data the recipe is prepared on, so the folds of
  a cross-validation cannot leak into each other. The random forest
  article uses upstream, downstream and all-neighbour autocovariates in
  place of the shared-catchment variables, and the pairwise-distances
  article has a worked example.
- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  and [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  methods for `ihydro` objects. Printing an object lists the layers of
  its GeoPackage by group (it used to print the underlying list);
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  gives the size of the DEM and of the stream network (links, outlets,
  stream length, virtual length, subbasin area, sampling points) and the
  steps of the workflow that have been run;
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html) draws
  a map of the subbasins, streams, virtual streams and sampling points
  over the DEM or the flow accumulation.

### Bug fixes

- [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md):
  - an `inv_function` with more than one statement in its body failed
    when the weights were computed on the fly (`iDW_file = NULL`);
  - `iDW_file` given as the path of a GeoPackage, which the
    documentation allows, was rejected (“`iDW_file` must be of class ”).
- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md):
  - `burn_slope_depth` without `burn_depth` burned nothing in
    [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
    (without a message), and stopped
    [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
    with “argument is of length zero”. Each of the two burns now works
    on its own.
  - [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
    truncated `burn_depth` to an integer, so a depth below 1 meant no
    burn.
  - `depression_corr = NULL`, documented as “no correction”, ran
    `"fill"`. There is now a `"none"` choice (`NULL` is read as
    `"none"`); the default is still `"fill"`.
  - The input DEM was stored in the GeoPackage as `Elevation`, not
    `dem_raw` as documented. Rasters are now stored under their
    documented names. GeoPackages made by earlier versions keep
    `Elevation`.
  - `stream_keep_thresh` without `burn_streams` now gives a clear error.
- Link IDs that are round numbers of 100,000 or more (100000, 200000, …)
  were written as `"1e+05"`, `"2e+05"`, … wherever they were turned into
  text, which did not match the same IDs in the database: in
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md),
  the flow paths of the tributaries that join such a link stopped at the
  confluence, so catchments, attributes and distances below it were
  incomplete, without a message. This affects only networks with 100,000
  links or more. Link IDs are now written in full everywhere.
- [`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
  returns `link_id` as text from tables too, as it did from vector
  layers (it was numeric in `stream_points_attr`). A table read with
  `collect = FALSE` keeps the stored type.
- [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md):
  - run again on the same GeoPackage, it added a second set of groups to
    `unnest_catchment` instead of replacing the first;
  - it now stops with an error, instead of running without end, when the
    downstream links of some tributaries do not lead to an outlet.
- [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md),
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  and
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  dropped requested `sample_points` and `link_id`s that are not in the
  network without a message, and when none was left,
  [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
  failed with an error about the database. Targets that are not found
  now give a warning, and an error if none is found.
- [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md):
  a piece of a link split at sampling points that is a single cell long
  had a `link_lngth` of 0; it now has the length of its cell step.
- [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
  on a network whose flow paths have not been traced says so, and to run
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md).
  It failed with “no such table: us_flowpaths”.
- [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
  failed with “Query execution failed, cannot open layer” when colour
  output was on (e.g. `R_CLI_NUM_COLORS` set, as pkgdown and some IDEs
  do): its workers built their SQL from the printed
  [`show_query()`](https://dplyr.tidyverse.org/reference/explain.html),
  which dbplyr highlights with ANSI codes. They now use
  [`dbplyr::sql_render()`](https://dbplyr.tidyverse.org/reference/sql_build.html).
- `stream_lines` (from
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md))
  ran half a cell beside the stream cells. Rasters were written to the
  GeoPackage with GDAL’s default
  `GRID_CELL_ENCODING=grid-value-is-center`, which tags them
  `AREA_OR_POINT=Point`; for such rasters, WhiteboxTools 2.4.0 writes
  the vertices of vectorised streams on the cell corners. Rasters are
  now written as `grid-value-is-area` (only the tag changes: extent and
  values are the same), and lines from GeoPackages made by earlier
  versions are moved onto the cell centres, where the rasters,
  `stream_links`, `stream_points` and `snapped_points` are, so each
  link’s outlet lies on its line. Lengths and attributes are unchanged.
  The trimming of
  [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  (`stream_keep_thresh`) works on rasters derived from the input DEM, so
  it was affected only for DEMs that are themselves tagged
  `AREA_OR_POINT=Point`: for those, the overlap with `burn_streams` was
  measured half a cell beside the stream cells, and is now measured on
  them.
- [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  computed the outlet-targeted weights (iFLO, HAiFLO) of every catchment
  in the unnested group of each requested target, not only of the
  targets (13 catchments for a single site on the example data). It now
  computes only the requested targets, and lists them in a new
  `weight_targets` table of the weight file.
  [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  checks it, and stops with an error when `iDW_file` has no outlet
  weights for some of its targets, instead of reading `NA` weights.
  Weight files from earlier versions hold whole groups and are used as
  before.
- `prep_weights(return_products = TRUE)` failed with “Layer not found”:
  it read layers named `iFLO` and `HAiFLO`, which are stored per
  unnested group (`iFLO_unn_group<id>`). It now returns, for iFLO and
  HAiFLO, a `SpatRaster` with one layer per group. The example now reads
  the `unnest_catchment` lookup from the hydrology GeoPackage, where it
  is stored.

### Internal

- The code that builds the network was reorganised for readability,
  without changing what it computes: long functions are split into named
  steps, D8 flow directions are defined in one place (`R/d8.R`) and the
  links above and below a link are read from them, argument checks and
  the set-up of WhiteboxTools and terra are shared helpers, and internal
  functions are named with a leading dot. Every layer, table and
  returned object of the workflow (untrimmed networks, with and without
  sampling points, on one and on several workers) was compared before
  and after, and is identical, the CRS description and ring direction
  above aside.

### Documentation

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rspatial.github.io/terra/reference/summary.html)
  and [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  of `ihydro` objects are shown in the README, in the examples of their
  help page (which run on the website, with their output and maps), and
  in the articles, where
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  replaces the maps that showed the same layers.
- The help pages of all functions follow one layout: what the function
  does, how (Details), every argument with its type, meaning and
  default, the layers and tables written, related functions, and an
  example. The examples build on one small network and were run; several
  of the old ones could not run (undefined objects, layers and arguments
  that do not exist).
  [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
  had no title and described an argument it does not have, and
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  said it reuses an existing weight file, which it refuses.
- The documentation is now a pkgdown website,
  <https://p-schaefer.github.io/ihydro/>. The README is reduced to
  installation, and its content moved to vignettes with more figures:
  [`vignette("ihydro")`](https://p-schaefer.github.io/ihydro/articles/ihydro.md)
  (get started: the whole workflow),
  [`vignette("hydrology")`](https://p-schaefer.github.io/ihydro/articles/hydrology.md),
  [`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md),
  [`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md)
  and
  [`vignette("ssn")`](https://p-schaefer.github.io/ihydro/articles/ssn.md),
  plus a website article on random forest modelling.
- [`vignette("landscape-attributes")`](https://p-schaefer.github.io/ihydro/articles/landscape-attributes.md)
  follows the **hydroweight** tutorial: the weight surfaces of one site,
  its attributes for numeric, categorical and polygon layers, nested
  sites, the choice of `inv_function`, and the effect of the stream
  threshold on the weighted attributes.
- New
  [`vignette("stream-keep")`](https://p-schaefer.github.io/ihydro/articles/stream-keep.md):
  how `stream_keep_thresh` trims the DEM network to `burn_streams`, how
  trimmed tributaries merge into the stream they joined, and the virtual
  streams that keep the trimmed network connected, on the example data.

## ihydro 0.1.2

### Breaking changes

- Pairwise distances from
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  (also run by
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  and
  [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  with `pwise_dist = TRUE`) are now point-to-point in-stream distances.
  **They change for every pair, so results from earlier versions are not
  comparable.**
  - Before, path lengths were sums of whole links, the origin and
    destination links included, so a link paired with itself had its own
    length instead of 0.
  - Flow-unconnected distances (`undirected_path_length` in
    `funcon_pwise_dist`) also counted the junction link twice: the first
    link below the confluence where the two branches meet, which the
    in-stream path between them never runs along. These pairs change the
    most.
  - Each link is now represented by one point, set with the new
    `position` argument (`pwise_position` in
    [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
    and
    [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)):
    - `"site_outlet"` (default): links that end at a sampling point
      (those with a decimal `link_id`, e.g. `10.1`) are measured from
      the sampling point, other links from their midpoint. Distances
      between sampling points are then exact, as in SSN models.
    - `"midpoint"`: every link from half way along it.
    - `"outlet"`: every link from its outlet (pour point).

    For flow-connected pairs the distance runs from the origin’s point
    down to the destination’s point. For flow-unconnected pairs it is
    the sum of the lengths from each point down to the confluence where
    they meet. A link with itself is 0 apart.
  - The distances are taken from the `ds_flowpaths` paths, and no longer
    from ordering links by `USChnLn_Fr`.
  - `prop_shared_catchment` and `prop_shared_logcatchment` are
    unchanged, except for zero-length links paired with themselves.
    Those were 0 and are now 1, like every other link paired with
    itself.

## ihydro 0.1.1

### Breaking changes

- Trimming DEM streams to `burn_streams` (`stream_keep_thresh`) could
  remove a stretch between two kept ones. The kept part above such a gap
  ended without a downstream link, so catchments of the links below it
  missed that area (on the example data, 12 of 1,179 links missed more
  than half). Such links are now reconnected by default, which changes
  the topology, catchments and attributes of networks trimmed with
  `stream_keep_thresh`. The repair is chosen with
  `process_hydrology(stream_keep_connect = )`:
  - `"reconnect"` (default; `generate_vectors(reconnect_gaps = TRUE)`):
    keep the trimmed network and point each link that ends at a gap to
    the link its D8 flow path reaches. Only the topology is repaired:
    stream lines, raster-derived attributes (stream orders,
    `USChnLn_Fr`, `USChnLn_To`) and distances along the network still
    have the gaps.
  - `"fill"` (`process_flowdir(stream_keep_fill = TRUE)`): also keep the
    D8 flow path downstream of every kept stream cell, so gaps cannot
    occur. The network gains the gap stretches as links.
  - `"none"`: the previous behaviour;
    [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
    now warns about links that end at a gap.

  Networks built without `stream_keep_thresh` have no gaps and are not
  changed.

### Bug fixes

- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  with `stream_keep_thresh`:
  - `dem_streams_d8_sub` is now a subset of `dem_streams_d8`.
    Re-rasterising the kept lines marked a few cells beside the D8
    network, which formed stray one- or two-cell links.
  - Each DEM stream line was snapped to the sample points of all lines,
    not only its own (a vectorised
    [`st_snap()`](https://r-spatial.github.io/sf/reference/geos_binary_ops.html)).
    This took time quadratic in the network size and could move vertices
    onto neighbouring lines’ points.
  - The overlap of DEM stream pieces with the burn lines no longer
    unions all burn-line buffers into one polygon; each piece is
    intersected only with the buffers it touches, split over the future
    workers. The overlaps are the same.
  - The `future_map2()` that splits the stream lines sets `seed = NULL`,
    so multisession workers no longer warn about random numbers.
- [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  accepts `mem_fraction` of exactly 0.1 and 0.9, as its message says,
  and its documentation no longer says that larger values only give a
  warning.

## ihydro 0.1.0

### Breaking changes

- Outlet-targeted weights (`iFLO`, `HAiFLO`) from
  [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  change for most catchments, and weight files made by 0.0.3 and earlier
  should be rebuilt:
  - `iFLO` is now the inverse flow distance to each target’s outlet.
    Before, the distance was taken relative to a catchment minimum that
    usually came from a cell just outside the catchment, so distances
    were too long.
  - `HAiFLO` is now `iFLO * (dem_accum_d8 + 1)` with the outlet cell set
    to `NA`, as `HAiFLS` and as in hydroweight. Before, it used
    `dem_accum_d8` and kept the outlet.
- All four weighting layers (`iFLS`, `HAiFLS`, `iFLO`, `HAiFLO`) now
  equal those of
  [`hydroweight::hydroweight()`](https://rdrr.io/pkg/hydroweight/man/hydroweight.html)
  (tested in `tests/testthat/test-hydroweight-comparison.R`).
- [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md):
  - Distance-weighted means and SDs of numeric layers are now the
    weighted statistics over all catchment cells. Before, subbasins were
    pooled by cell count instead of by weight (an operator-precedence
    error).
  - Distance-weighted SDs and variances follow `distwtd_sd` of
    [`hydroweight::hydroweight_attributes()`](https://rdrr.io/pkg/hydroweight/man/hydroweight_attributes.html):
    `sqrt(sum(w (x - mu)^2) / (sum(w) (M - 1) / M))`, with `M` the
    number of cells with a non-zero weight. A layer that is constant in
    a catchment now has SD 0 instead of `NA`.
  - Lumped SDs are now exact sample SDs; before, they were slightly
    inflated (by about 1 / (2 n) per subbasin).
- [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
  returns one `MULTIPOLYGON` per link: the exact union of the link’s
  upstream subbasins. Before, polygons were buffered by +/- 0.1 m and
  had holes filled. This left slivers in outside cells and added pockets
  that drain elsewhere. `Catchment_poly` caches made by older versions
  are rebuilt automatically.

### Performance and storage

- [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  sums cell values per subbasin with grouped sums and adds them over
  each target’s upstream subbasins, instead of looping in R over every
  (layer, weight) pair of every subbasin. Catchment polygons are only
  built when lumped medians or quantiles are requested.
- [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  computes outlet weights from subbasins, one unnested group at a time
  on the group’s extent, and writes each group as soon as it is done.
  This removes the per-group full-extent temporary rasters and the
  catchment polygons from that step.
- Catchment polygons are about 17x smaller.
- `Subbasins_poly`, `Catchment_poly` and `stream_links` are indexed on
  `link_id`.

### Other changes

- [`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md):

  - Validated against the SSNbler workflow run step by step (identical
    edges, sites, distance matrices and SSN2 model fits;
    `tests/testthat/test-ihydro_to_ssn.R`).
  - Works with only `obs` or only `pred` sites.
  - New `ssn_path` argument.
  - `lsn_path` defaults to a new temporary directory.
  - The SSN object is checked with
    [`SSNbler::ssn_check()`](https://rdrr.io/pkg/SSNbler/man/ssn_check.html)
    (a warning if it is not valid), instead of the check
    `ssn_assemble()` skips when `verbose = FALSE`.
  - Fuller documentation, with an example.

- [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md):
  splitting subbasins at sampling points no longer depends on the
  whitebox working directory inside parallel workers. With
  `plan(multisession)` it could fail with “filename is empty”.

- Functions remove the temporary folders they create, also when they
  fail, and no longer delete a `temp_dir` passed in by the user.

- `sfheaders` is no longer needed; `Hmisc` moved to Suggests;
  `hydroweight` added to Suggests (for the comparison tests).

## ihydro 0.0.3

- Lumped medians and quantiles are attached to the right links when a
  task holds several links.
- [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
  writes layers on the DEM grid when the DEM has `NA` margins.
- terra and whitebox options are restored after every function.
- [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
  balances work across workers and writes finished batches as it goes.
