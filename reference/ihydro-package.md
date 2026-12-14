# ihydro: Stream Network Analysis and Upstream Landscape Attributes

Implements workflows associated with geospatial analysis of aquatic
systems. Uses user defined Digital Elevation Models (DEM) to produce
attributed stream line vectors, catchment and subcatchment polygons, and
pairwise distances among stream segments. Sampling points may be
inserted to stream network. Landscape attributes of upstream catchments
are summarised with lumped and inverse-distance weighting schemes (iFLS,
HAiFLS, iFLO, HAiFLO) defined as in 'hydroweight' (Kielstra et al.
2021). Spatial autocorrelation along the network can be accounted for
with distance matrices between reaches, autocovariates of a response at
nearby reaches (also as a 'tidymodels' recipe step), and spatial stream
network ('SSN') models.

## Details

Start with
[`process_hydrology()`](https://p-schaefer.github.io/ihydro/reference/process_hydrology.md),
which builds the stream network of a DEM and returns an `ihydro` object.
The object stands for a GeoPackage that holds every layer:
[print()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
lists the layers,
[summary()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
gives the size of the network and the steps of the workflow that have
been run, and
[plot()](https://p-schaefer.github.io/ihydro/reference/ihydro-methods.md)
maps it.
[`ihydro_layers()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
and
[`read_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
give access to the layers, and
[`as_ihydro()`](https://p-schaefer.github.io/ihydro/reference/ihydro-access.md)
reopens the file in a later session.

From the network:
[`get_catchment()`](https://p-schaefer.github.io/ihydro/reference/get_catchment.md)
delineates the catchment of any reach or sampling point;
[`process_loi()`](https://p-schaefer.github.io/ihydro/reference/process_loi.md),
[`prep_weights()`](https://p-schaefer.github.io/ihydro/reference/prep_weights.md)
and
[`fasttrib_points()`](https://p-schaefer.github.io/ihydro/reference/fasttrib_points.md)
summarise the landscape upstream of them, lumped or weighted by flow
distance; and
[`generate_pdist()`](https://p-schaefer.github.io/ihydro/reference/generate_pdist.md)
measures the distances between them along the streams. For the spatial
autocorrelation of what is measured in streams,
[`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md)
makes distance matrices between reaches (e.g. to group sites for spatial
cross-validation),
[`autocovariate()`](https://p-schaefer.github.io/ihydro/reference/autocovariate.md)
and
[`step_autocovariate()`](https://p-schaefer.github.io/ihydro/reference/step_autocovariate.md)
summarise a response at nearby reaches as a predictor, and
[`ihydro_to_ssn()`](https://p-schaefer.github.io/ihydro/reference/ihydro_to_ssn.md)
prepares a spatial stream network model.

[`vignette("ihydro")`](https://p-schaefer.github.io/ihydro/articles/ihydro.md)
goes through the whole workflow.

## See also

Useful links:

- <https://github.com/p-schaefer/ihydro>

- <https://p-schaefer.github.io/ihydro/>

- Report bugs at <https://github.com/p-schaefer/ihydro/issues>

## Author

**Maintainer**: Patrick Schaefer <ecopulseanalytics@gmail.com>
([ORCID](https://orcid.org/0009-0006-5918-9217))

Authors:

- Patrick Schaefer <ecopulseanalytics@gmail.com>
  ([ORCID](https://orcid.org/0009-0006-5918-9217))
