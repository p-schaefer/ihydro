# Compute pairwise in-stream distances between links

Computes the in-stream distance between pairs of stream links, for pairs
that are flow-connected (one is upstream of the other) and pairs that
are flow-unconnected (on different branches that meet downstream), and
the proportion of catchment area that flow-connected pairs share. The
results are written to the GeoPackage.

## Usage

``` r
generate_pdist(
  input,
  verbose = FALSE,
  return_products = FALSE,
  pwise_all_links = FALSE,
  position = c("site_outlet", "midpoint", "outlet")
)
```

## Arguments

- input:

  An `ihydro` object from
  [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md).

- verbose:

  Logical. If `TRUE`, progress messages are printed. Default `FALSE`.

- return_products:

  Logical. If `TRUE`, the two tables are also returned in the result
  (`fcon_pwise_dist`, `funcon_pwise_dist`, as tibbles). Default `FALSE`.

- pwise_all_links:

  Logical. If `TRUE`, distances are computed between all links, which
  can be slow and large for big networks. If `FALSE` (default), only
  from the links that end at a sampling point (to every link downstream
  of them, and between them).

- position:

  Character. Where on each link the distances are measured from:
  `"site_outlet"` (default), `"midpoint"` or `"outlet"`. See Details.

## Value

The `ihydro` object `input`. Its GeoPackage gains the tables

- `fcon_pwise_dist`: the flow-connected pairs, with `origin`,
  `destination`, `directed_path_length`, `undirected_path_length`,
  `prop_shared_catchment` and `prop_shared_logcatchment`;

- `funcon_pwise_dist`: the flow-unconnected pairs, with the same
  columns.

## Details

Distances are point-to-point lengths along the streams, in the units of
`link_lngth`, between one point on each link. `position` chooses the
point:

- `"site_outlet"` (default): links that end at a sampling point are
  measured from their outlet, all other links from their midpoint.
  [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  splits the stream at each sampling point and gives the link above it a
  decimal `link_id` (e.g. `10.1`), so links with a decimal `link_id` are
  measured from the sampling point itself, and distances between
  sampling points are exact (as in SSN models). Without sampling points
  this is the same as `"midpoint"`.

- `"midpoint"`: every link is measured from half way along it. Two links
  that meet at one confluence are then a positive distance apart.

- `"outlet"`: every link is measured from its outlet (pour point).

The two tables:

- **Flow-connected pairs** (`fcon_pwise_dist`; the origin is upstream
  of, or the same link as, the destination): `directed_path_length` is
  the length from the origin's point down to the destination's point,
  and `undirected_path_length` is the same value. A link with itself has
  distance 0. `prop_shared_catchment` is the origin's catchment area as
  a proportion of the destination's (`prop_shared_logcatchment` the same
  for log-areas).

- **Flow-unconnected pairs** (`funcon_pwise_dist`; links on different
  branches that share a downstream link): `undirected_path_length` is
  `a + b`, where `a` and `b` are the lengths from each link's point down
  to the confluence where the two branches meet. The link below that
  confluence, and everything further downstream, are not part of the
  distance. `directed_path_length`, `prop_shared_catchment` and
  `prop_shared_logcatchment` are 0.

For example, with `position = "midpoint"`, a link A that flows directly
into a link J is `len(A)/2 + len(J)/2` from it; two links A and B that
meet at one confluence are `len(A)/2 + len(B)/2` apart; and with A
flowing through X to a confluence with B, A and B are
`len(A)/2 + len(X) + len(B)/2` apart. With `position = "outlet"` these
are `len(J)`, 0 and `len(X)`. With `position = "site_outlet"`, the
half-lengths of sampled links are left out: if A and B are sampled and X
is not, A and B are `len(X)` apart, and A is `len(J)/2` from an
unsampled J.

Distances are rounded to 6 decimal places. In networks with virtual
streams (see
[`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)),
they include them.
[`vignette("pairwise-distances")`](https://p-schaefer.github.io/ihydro/articles/pairwise-distances.md)
has worked examples.

## See also

[`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md),
which can run this function (`pwise_dist = TRUE`), and
[`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
for spatial stream network models.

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

hydro <- generate_pdist(hydro)
#> Error: object 'hydro' not found

# Distances from the first sampling point to the links below it
site_link <- read_ihydro(hydro, "snapped_points")$link_id[1]
#> Error: object 'hydro' not found
fcon <- read_ihydro(hydro, "fcon_pwise_dist")
#> Error: object 'hydro' not found
from_site <- fcon[fcon$origin == site_link, ]
#> Error: object 'fcon' not found

lines <- merge(
  read_ihydro(hydro, "stream_lines"),
  from_site,
  by.x = "link_id",
  by.y = "destination"
)
#> Error in h(simpleError(msg, call)): error in evaluating the argument 'x' in selecting a method for function 'merge': object 'hydro' not found
plot(lines["directed_path_length"])
#> Error in (function (cond) .Internal(C_tryCatchHelper(addr, 1L, cond)))(structure(list(message = "object of type 'closure' is not subsettable",     call = lines["directed_path_length"], object = new("standardGeneric",         .Data = function (x, ...)         standardGeneric("lines"), generic = structure("lines", package = "graphics"),         package = "graphics", group = list(), valueClass = character(0),         signature = "x", default = new("derivedDefaultMethod",             .Data = function (x, ...)             UseMethod("lines"), target = new("signature", .Data = "ANY",                 names = "x", package = "methods"), defined = new("signature",                 .Data = "ANY", names = "x", package = "methods"),             generic = structure("lines", package = "graphics")),         skeleton = (new("derivedDefaultMethod", .Data = function (x,             ...)         UseMethod("lines"), target = new("signature", .Data = "ANY",             names = "x", package = "methods"), defined = new("signature",             .Data = "ANY", names = "x", package = "methods"),             generic = structure("lines", package = "graphics")))(x,             ...))), class = c("notSubsettableError", "error", "condition"))): error in evaluating the argument 'x' in selecting a method for function 'plot': object of type 'closure' is not subsettable
# }
```
