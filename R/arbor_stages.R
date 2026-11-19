# The wood and instance steps of arbor 1.1.5 (https://github.com/r-lidar/arbor, Jean-Romain Roussel, GPL >= 3). The C++ is in
# src/arbor (see src/arbor/NOTICE). These wrappers are arbor's R functions for the same steps, kept to the part that does not
# read QSM files. Results follow arbor's own, except that its hybrid thinning (see tls_arbor_segment) was not bit-identical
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

#' Diameter, position and height of each tree, from arbor's QSM
#'
#' Builds arbor 1.1.5's quantitative structure model (QSM) of every tree of `min_height` metres or more and reads its diameter
#' at breast height and its height, as `arbor::qsf()`, `arbor::qsm_dbh()` and `arbor::qsm_stats()` do. The model code is
#' arbor's (src/arbor); the meshes, the model files and the plots are not included.
#'
#' @param las The LAS of [tls_arbor_segment()], restricted to the points of trees (`treeID > 0`).
#' @param params Parameters from [tls_arbor_params()].
#' @param min_height Smallest tree height that gets a model, in metres (2 or more).
#' @param bh Breast height, in metres.
#' @return A data.table of `treeID`, `dbh_cm`, `x` and `y` (the centre of the diameter circle) and `H` (the height of the
#'   model above the base of its main axis), one row per modelled tree.
#' @export
tls_arbor_qsm <- function(las, params = tls_arbor_params(), min_height = 2, bh = 1.3) {
  models <- qsf_cpp(las@data, min_height, params)
  models <- models[order(as.numeric(names(models)))]
  rows <- lapply(models, function(m) {
    dbh <- qsm_dbh_cpp(m, bh)
    root <- m[m$axis_ID == 1L, ][1L, ]
    data.table::data.table(dbh_cm = dbh$dbh * 100, x = dbh$x, y = dbh$y, H = round(max(m$endZ) - root$startZ, 3))
  })
  trees <- data.table::rbindlist(rows, idcol = "treeID")
  trees$treeID <- as.integer(trees$treeID)
  trees[, c("treeID", "dbh_cm", "x", "y", "H")]
}
