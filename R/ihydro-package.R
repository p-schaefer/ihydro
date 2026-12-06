#' @details
#' Start with [process_hydrology()], which builds the stream network of a DEM
#' and returns an `ihydro` object. The object stands for a GeoPackage that
#' holds every layer: [print()][print.ihydro] lists the layers,
#' [summary()][summary.ihydro] gives the size of the network and the steps of
#' the workflow that have been run, and [plot()][plot.ihydro] maps it.
#' [ihydro_layers()] and [read_ihydro()] give access to the layers, and
#' [as_ihydro()] reopens the file in a later session.
#'
#' From the network: [get_catchment()] delineates the catchment of any reach
#' or sampling point; [process_loi()], [prep_weights()] and
#' [fasttrib_points()] summarise the landscape upstream of them, lumped or
#' weighted by flow distance; and [generate_pdist()] measures the distances
#' between them along the streams. For the spatial autocorrelation of what
#' is measured in streams, [pairwise_matrix()] makes distance matrices
#' between reaches (e.g. to group sites for spatial cross-validation),
#' [autocovariate()] and [step_autocovariate()] summarise a response at
#' nearby reaches as a predictor, and [ihydro_to_ssn()] prepares a spatial
#' stream network model.
#'
#' `vignette("ihydro")` goes through the whole workflow.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats kmeans
#' @importFrom stats setNames
#' @importFrom utils capture.output
#' @importFrom utils data
#' @importFrom utils write.csv
## usethis namespace: end
NULL
