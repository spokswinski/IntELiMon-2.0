# The wood and instance steps of arbor 1.1.5 (https://github.com/r-lidar/arbor, Jean-Romain Roussel, GPL >= 3). The C++ is in
# src/arbor (see src/arbor/NOTICE). These wrappers are arbor's R functions for the same steps, kept to the part that does not
# read QSM objects. Results follow arbor's own, except that its hybrid thinning (see tls_arbor_segment) was not bit-identical
# to the installed arbor 1.1.5 binary in the check of docs/arbor_port.md.

# Adds or replaces columns of a LAS without copying the point cloud. Each value is recycled to a new full-length vector, so the
# C++ code can write to it in place.
arbor_set_columns <- function(las, ...) {
  n <- lidR::npoints(las)
  columns <- lapply(list(...), rep_len, length.out = n)
  data <- data.table::setDT(as.list(las@data))
  data.table::set(data, j = names(columns), value = columns)
  las@data <- data
  las
}

#' arbor's default parameters
#'
#' @return The nested parameter list of the arbor steps in [tls_arbor_segment()].
#' @export
tls_arbor_params <- function() default_arbor_params_cpp()

#' Wood and tree instances of a scan, with arbor's steps
#'
#' Hybrid thinning of the cloud to 2 cm, ground and height above ground, wood likelihood, wood and foliage classes, tree seeds
#' and tree instances: arbor 1.1.5's steps, which this package carries (src/arbor). QSM and diameters are not included.
#'
#' @param las A TLS LAS read by [lidR::readTLSLAS()], with only X, Y and Z needed.
#' @param params Parameters from [tls_arbor_params()].
#' @param res Voxel size of the thinning, in metres.
#' @return The thinned `las` with the columns `hag` (height above ground), `pwood` (wood likelihood), `foliage` (0 for wood, 1
#'   or 2 for foliage) and `treeID` (0 for no tree).
#' @export
tls_arbor_segment <- function(las, params = tls_arbor_params(), res = 0.02) {
  las <- las[C_homogeneization(las@data, res)]
  if (!"Classification" %in% names(las)) las <- arbor_set_columns(las, Classification = 0L)
  las <- lidR::add_lasattribute(las, 0, "hag", "Height Above Ground")
  segment_ground_cpp(las@data, params)
  las <- arbor_set_columns(las, pwood = 0)
  las <- lidR::add_lasattribute_manual(las, name = "pwood", desc = "wood likelyhood", type = "float")
  wood_likelihood_cpp(las@data, params)
  las <- arbor_set_columns(las, UserData = 0L, passage = 0L, foliage = 1L)
  las <- lidR::add_lasattribute_manual(las, name = "passage", desc = "passage points", type = "int")
  las <- lidR::add_lasattribute_manual(las, name = "foliage", desc = "foliage: 1 or 2 wood: 0", type = "char")
  segment_semantic_cpp(las@data, params)
  cloud <- las@data
  cloud[["treeID"]] <- -1L # the C++ code writes into memory R has allocated
  seeds <- find_seeds_cpp(cloud, params)
  seeds <- suppressWarnings(lidR::LAS(seeds, lidR::header(las)))
  rm(cloud)
  las <- arbor_set_columns(las, treeID = 0L)
  segment_instance_cpp(las@data, seeds@data, params)
  lidR::add_lasattribute_manual(las, name = "treeID", desc = "Unique ID per tree", type = "int")
}
