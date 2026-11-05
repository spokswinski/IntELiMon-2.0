#' Noise threshold by range
#'
#' Scales a neighbour distance with the laser footprint, `beam_exit + divergence * range`, keeping the
#' value set at a reference range. Defaults give the production 5 cm at 5 m, with the BLK360 beam from the
#' Leica user manuals: 0.4 mrad divergence (FWHM, full angle) and 2.25 mm at the front window.
#'
#' @param range Distance from the scanner in metres.
#' @param d_ref Threshold at `ref_range`, in metres.
#' @param ref_range Range where the threshold equals `d_ref`, in metres.
#' @param beam_exit Beam diameter at the front window, in metres.
#' @param divergence Beam divergence as a full angle, in radians.
#' @return The threshold in metres for each range.
#' @export
noise_threshold <- function(range, d_ref = 0.05, ref_range = 5, beam_exit = 0.00225, divergence = 0.0004) {
  d_ref * (beam_exit + divergence * range) / (beam_exit + divergence * ref_range)
}

#' Which points pass the range-adaptive noise filter
#'
#' A point is kept if its `n` nearest neighbours are all closer than [noise_threshold()] at its range.
#' With `divergence = 0` this is the production 1.2.1 filter.
#'
#' @param xyz Three-column matrix of coordinates with the scanner at the origin, before normalizing height.
#' @param n Neighbours that must be within the threshold.
#' @param ... Passed to [noise_threshold()].
#' @return A logical vector.
#' @export
noise_filter_keep <- function(xyz, n = 2L, ...) {
  neighbours <- nabor::knn(xyz, k = n + 1L)$nn.dists[, -1L, drop = FALSE]
  limit <- noise_threshold(sqrt(rowSums(xyz^2)), ...)
  rowSums(neighbours >= limit) == 0L
}

#' Range-adaptive noise filter for a LAS object
#'
#' @param las A `LAS` object with the scanner at the origin, before normalizing height.
#' @param ... Passed to [noise_filter_keep()].
#' @return The filtered `LAS` object.
#' @export
range_noise_filter <- function(las, ...) {
  keep <- noise_filter_keep(as.matrix(las@data[, c("X", "Y", "Z")]), ...)
  lidR::filter_poi(las, keep)
}
