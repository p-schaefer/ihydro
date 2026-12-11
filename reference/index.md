# Package index

## Hydrology workflow

Build the stream network from a DEM.
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
runs the other steps in one call.

- [`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md)
  : Build a stream network from a DEM in one call
- [`process_flowdir()`](https://p-schaefer.github.io/ihydro/reference/process_flowdir.md)
  : Derive flow direction, flow accumulation and streams from a DEM
- [`generate_vectors()`](https://p-schaefer.github.io/ihydro/reference/generate_vectors.md)
  : Build the stream network: lines, links, points and subbasins
- [`trace_flowpaths()`](https://p-schaefer.github.io/ihydro/reference/trace_flowpaths.md)
  : Trace the upstream and downstream flow paths of every link
- [`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
  : Compute pairwise in-stream distances between links
- [`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
  : Get the upstream catchments of links or sampling points

## Mapped streams

Check a mapped stream layer before it is burned into the DEM, and
compare the derived stream network with it.

- [`check_streams()`](https://p-schaefer.github.io/ihydro/reference/check_streams.md)
  : Check mapped streams for problems
- [`assess_streams()`](https://p-schaefer.github.io/ihydro/reference/assess_streams.md)
  : Compare the derived streams with the mapped streams

## Landscape attributes

Prepare layers of interest and summarise them over catchments.

- [`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md)
  : Prepare landscape layers of interest
- [`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
  : Prepare inverse distance weights
- [`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
  : Summarise landscape layers over upstream catchments

## Spatial autocorrelation

Account for the resemblance of nearby reaches: with folds of
neighbouring sites for cross-validation, with an autocovariate as a
predictor, or with a spatial stream network model.

- [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md)
  : Matrices of distance or dissimilarity between reaches
- [`combine_networks()`](https://p-schaefer.github.io/ihydro/reference/combine_networks.md)
  : Put the matrices of several networks in one
- [`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
  : Summarise a response at nearby reaches (an autocovariate)
- [`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
  : Autocovariate of a response, as a recipe step
- [`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
  : Convert an ihydro stream network to an SSN object

## Working with ihydro objects

- [`as.ihydro()`](https://p-schaefer.github.io/ihydro/reference/as.ihydro.md)
  [`as_ihydro()`](https://p-schaefer.github.io/ihydro/reference/as.ihydro.md)
  : Open an ihydro GeoPackage
- [`print(`*`<ihydro>`*`)`](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
  [`summary(`*`<ihydro>`*`)`](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
  [`print(`*`<summary.ihydro>`*`)`](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
  [`plot(`*`<ihydro>`*`)`](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
  : Print, summarise and plot an ihydro object
- [`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro_layers.md)
  : List the layers of an ihydro GeoPackage
- [`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/read_ihydro.md)
  : Read a layer of an ihydro GeoPackage

## Example data and package

- [`ex_data()`](https://p-schaefer.github.io/ihydro/reference/ex_data.md)
  : Load an example data layer
- [`ihydro`](https://p-schaefer.github.io/ihydro/reference/ihydro-package.md)
  [`ihydro-package`](https://p-schaefer.github.io/ihydro/reference/ihydro-package.md)
  : ihydro: Integrated hydrology tools for aquatic environmental science
