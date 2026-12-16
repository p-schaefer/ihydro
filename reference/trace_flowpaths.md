# Trace the upstream and downstream flow paths of every link

Finds, for every stream link, all links downstream and all links
upstream of it, and stores them as lookup tables in the GeoPackage.
Catchments, landscape attributes and in-stream distances are all built
on these tables. Optionally computes pairwise in-stream distances with
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md).
This is the third step of the hydrology workflow.

## Usage

``` r
trace_flowpaths(
  input,
  temp_dir = NULL,
  pwise_dist = FALSE,
  pwise_all_links = FALSE,
  pwise_position = c("site_outlet", "midpoint", "outlet"),
  return_products = FALSE,
  verbose = FALSE
)
```

## Arguments

- input:

  An `ihydro` object from
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md).

- temp_dir:

  Character, or `NULL` (default) for a new temporary directory.
  Directory for intermediate files. It is removed at the end only if
  this call created it.

- pwise_dist:

  Logical. If `TRUE`, pairwise in-stream distances are computed with
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md).
  Default `FALSE`.

- pwise_all_links:

  Logical. Only used with `pwise_dist`: if `TRUE`, distances are
  computed between all links; if `FALSE` (default), only from the links
  that end at a sampling point. Passed to
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md).

- pwise_position:

  Character. Only used with `pwise_dist`: where on each link the
  distances are measured from, `"site_outlet"` (default), `"midpoint"`
  or `"outlet"`. Passed to
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  as `position`.

- return_products:

  Logical. If `TRUE`, the tables are also returned in the result
  (`us_flowpaths`, `ds_flowpaths`, `unnest_catchments`, and the distance
  tables with `pwise_dist`). Default `FALSE`.

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

## Value

The `ihydro` object `input`. Its GeoPackage gains the tables

- `ds_flowpaths`: one row per link (`origin_link_id`) and link
  downstream of it (`destination_link_id`);

- `us_flowpaths`: one row per link (`pour_point_id`) and link upstream
  of it (`origin_link_id`);

- `unnest_catchment`: the group (`unn_group`) of every link (`link_id`);

- `fcon_pwise_dist`, `funcon_pwise_dist` and `pdist_settings`: with
  `pwise_dist`, the pairwise distances (see
  [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)).

## Details

The downstream path of a link is followed through the downstream links
recorded by
[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
(`dslink_id1` in `stream_links_attr`), tributary by tributary, starting
with the tributaries that leave the network. The upstream paths are the
downstream paths read in reverse. Every link is on its own path: it is
its own first downstream and upstream link.

The function also groups the links so that no two catchments in a group
overlap (`unnest_catchment`).
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
stores the outlet-targeted weights of each group in one raster.

Running the function again replaces the tables.

## See also

[`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
for the previous step,
[`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
and
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
for what the tables are used for, and
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
for the whole workflow in one call.

## Examples

``` r
# \dontrun{
# A stream network with sampling points, from the example data
hydro <- process_hydrology(
  dem = ex_data("elev_ned_30m.tif"),
  output_filename = tempfile(fileext = ".gpkg"),
  threshold = 1000L,
  burn_streams = ex_data("streams.shp"),
  points = ex_data("sites_nc.shp"),
  site_id_col = "site_id",
  snap_distance = 250,
  break_on_noSnap = FALSE
)
#> Warning: Could not snap: 23, 30, 31, 59, 67

# process_hydrology() has already traced the flow paths; trace_flowpaths()
# is run on its own after generate_vectors(), or to add the distances
hydro <- trace_flowpaths(hydro, pwise_dist = TRUE)

# The link that ends at the sampling point of site 20, in the middle of a
# network: tributaries upstream of it, and a long way to the outlet
sites <- read_ihydro(hydro, "snapped_points")
site <- sites[sites$site_id == "20", ]

# All links upstream of it, and all links downstream of it
upstream <- read_ihydro(hydro, "us_flowpaths") |>
  dplyr::filter(pour_point_id == site$link_id)
downstream <- read_ihydro(hydro, "ds_flowpaths") |>
  dplyr::filter(origin_link_id == site$link_id)

lines <- read_ihydro(hydro, "stream_lines")
plot(sf::st_geometry(lines), col = "grey70")
plot(
  sf::st_geometry(lines[lines$link_id %in% upstream$origin_link_id, ]),
  col = "blue", lwd = 2, add = TRUE
)
plot(
  sf::st_geometry(lines[lines$link_id %in% downstream$destination_link_id, ]),
  col = "red", lwd = 2, add = TRUE
)
plot(sf::st_geometry(site), pch = 21, bg = "white", cex = 1.5, add = TRUE)
legend(
  "bottomleft",
  legend = c("Upstream", "Downstream", "Site 20"),
  col = c("blue", "red", "black"), lwd = c(2, 2, NA), pch = c(NA, NA, 21),
  pt.bg = "white", bg = "white"
)

# }
```
