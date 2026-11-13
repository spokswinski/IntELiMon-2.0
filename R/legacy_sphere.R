# Legacy metrics. Reproduces the IntELiMon 1.2.1 spherical stage value for value, so models trained on
# the s_* metrics keep working. Its known defects are kept on purpose and must not be fixed here: new
# work goes in the sv_* metrics. See docs/spherical_voxels.md.

legacy_deg <- 57.2958
legacy_height_bins <- c(0.5, 1, 1.5, 2, 40)

#' Production 1.2.1 voxel proportions
#'
#' @param x A `ptx_counts` object.
#' @return A list with `prop`, a \[row, column, shell\] array flipped to production raster order,
#'   where `NA` marks production's occluded voxels, and `gaps`, its first-layer matrix.
#' @export
legacy_proportions <- function(x) {
  flip <- rev(seq_len(nrow(x$pulses)))
  pulses <- x$pulses[flip, , drop = FALSE]
  returns <- x$returns[flip, , drop = FALSE]
  # Production aggregates with terra (1.7.78), whose sum over a partial block at the grid edge is NaN, so a scan whose rows or
  # columns are not a multiple of agg_factor loses its last cell row or column. Rows are flipped, so the last scan row is row 1.
  partial <- matrix(FALSE, nrow(pulses), ncol(pulses))
  if (!is.null(x$n_col) && x$n_col %% x$agg_factor != 0) partial[, ncol(pulses)] <- TRUE
  if (!is.null(x$n_row) && x$n_row %% x$agg_factor != 0) partial[1, ] <- TRUE
  pulses[partial] <- NaN
  returns[partial] <- NaN
  prop <- array(NA_real_, dim(x$hits))
  cumulative <- matrix(0, nrow(pulses), ncol(pulses))
  prior <- NULL
  for (shell in seq_len(x$n_bins)) {
    hits <- x$hits[flip, , shell]
    hits[partial] <- NaN
    layer <- hits / (pulses - cumulative)
    if (is.null(prior)) {
      layer[which(pulses <= 0)] <- NA
    } else {
      layer[which(is.na(prior) | prior == 1)] <- NA
    }
    prop[, , shell] <- layer
    cumulative <- cumulative + hits
    prior <- layer
  }
  list(prop = prop, gaps = matrix(as.numeric(returns <= 0), nrow(pulses), ncol(pulses)))
}

# Regular Cartesian query points clipped to the plot cylinder, in production's order
legacy_query_points <- function(clip_radius, spacing, top) {
  xy <- seq(-10 - clip_radius, 10 + clip_radius, by = spacing)
  z <- seq(-10, top, by = spacing)
  grid <- expand.grid(x = xy, y = xy, z = z)
  grid[sqrt(grid$x^2 + grid$y^2) <= clip_radius, ]
}

legacy_angles <- function(x) {
  n_row_cell <- nrow(x$pulses)
  n_col_cell <- ncol(x$pulses)
  res_x <- 360 / x$n_col * x$agg_factor
  res_y <- 150 / x$n_row * x$agg_factor
  list(t = -180 + (seq_len(n_col_cell) - 0.5) * res_x, p = 90 - (seq_len(n_row_cell) - 0.5) * res_y)
}

legacy_summary_row <- function(z, data) {
  stats_for <- function(v) {
    n <- length(v)
    c(na_per = sum(v == 11000) / n * 100, zero_per = sum(v == 0) / n * 100, prop_mn = mean(v / 100),
      prop_sd = stats::sd(v / 100), prop_sk = e1071::skewness(v / 100), prop_ku = e1071::kurtosis(v / 100))
  }
  lower <- c(0, legacy_height_bins[-length(legacy_height_bins)])
  strata <- lapply(seq_along(lower), function(i) data[z > lower[i] & z <= legacy_height_bins[i]])
  values <- c(list(data), strata)
  labels <- c("lng", paste0("l", seq_along(lower)))
  out <- unlist(lapply(seq_along(values), function(i) {
    s <- stats_for(values[[i]])
    names(s) <- paste0("s_", labels[i], "_", names(s))
    s
  }))
  as.data.frame(as.list(out))
}

#' Spherical metrics by the production 1.2.1 method
#'
#' With `geometry = "production"` the output matches 1.2.1. With `geometry = "measured"`, only the voxel
#' positions change to the measured scan grid, which shows the effect of the geometry on its own.
#'
#' @param x A `ptx_counts` object.
#' @param dtm Terrain model as a `SpatRaster`.
#' @param geometry `"production"` or `"measured"`.
#' @param clip_radius,spacing Plot radius and query point spacing in metres.
#' @return A one-row data frame of `s_*` metrics.
#' @export
legacy_sphere_metrics <- function(x, dtm, geometry = c("production", "measured"), clip_radius = 15, spacing = 0.5) {
  geometry <- match.arg(geometry)
  shape <- legacy_proportions(x)
  top <- x$n_bins * x$bin_res
  query <- legacy_query_points(clip_radius, spacing, top)
  shells <- (seq_len(x$n_bins) - 0.5) * x$bin_res

  if (geometry == "production") {
    angles <- legacy_angles(x)
    t <- rep(angles$t, times = length(angles$p)) / legacy_deg
    p <- rep(angles$p, each = length(angles$t)) / legacy_deg
    # Production stacks a duplicate first shell holding the gaps layer ahead of the shells. Its
    # nearest-point search breaks those ties by tree structure, so the same search is used here.
    radius <- rep(c(shells[1], shells), each = length(t))
    centres <- cbind(-radius * cos(p) * cos(t), -radius * cos(p) * sin(t), radius * sin(p))
    values <- c(as.vector(t(shape$gaps)), as.vector(aperm(shape$prop, c(2, 1, 3))))
    id <- Morpho::mcNNindex(centres, as.matrix(query[, c("x", "y", "z")]), k = 1)
    centre <- as.data.frame(centres[id, ])
    names(centre) <- c("x", "y", "z")
    value <- values[id]
    rm(centres, values)
  } else {
    grid <- scan_grid(x)
    horizontal <- sqrt(query$x^2 + query$y^2)
    range <- sqrt(horizontal^2 + query$z^2)
    az_cols <- wrap_degrees(atan2(query$y, query$x) * 180 / pi - grid$az_col0) / grid$az_step
    col <- (floor(az_cols %% abs(360 / grid$az_step)) %/% x$agg_factor) %% ncol(x$pulses) + 1L
    row <- floor((atan2(query$z, horizontal) * 180 / pi - grid$el_row0) / grid$el_step) %/% x$agg_factor + 1L
    row <- pmin(pmax(row, 1L), nrow(x$pulses))
    shell <- pmin(pmax(floor(range / x$bin_res) + 1L, 1L), x$n_bins)
    # legacy_proportions flips rows, and a measured position should read the same pulses
    value <- shape$prop[cbind(nrow(x$pulses) + 1L - row, col, shell)]
    centre <- query[, c("x", "y", "z")]
  }
  value[is.na(value)] <- 11

  temp <- tempfile(fileext = ".las")
  on.exit(unlink(temp))
  points <- data.frame(X = centre$x, Y = centre$y, Z = centre$z, Intensity = as.integer(value * 1000))
  rlas::write.las(temp, legacy_las_header(), points)
  cylinder <- lidR::readLAS(temp)
  normalized <- suppressWarnings(lidR::normalize_height(cylinder, dtm))
  normalized <- lidR::filter_poi(normalized, Z > 0)
  legacy_summary_row(normalized@data$Z, normalized@data$Intensity)
}

# Same LAS header as the production script
legacy_las_header <- function() {
  rlas::header_create(data.frame(
    X = rep(0.001, 3), Y = rep(0.001, 3), Z = rep(0.001, 3), R = rep(0.001, 3), G = rep(0.001, 3), B = rep(0.001, 3),
    I = rep(0.001, 3), gpstime = rep(0L, 3), Intensity = rep(0L, 3), ReturnNumber = rep(0L, 3),
    NumberOfReturns = rep(0L, 3), ScanDirectionFlag = rep(0L, 3), EdgeOfFlightline = rep(0L, 3),
    Classification = rep(0L, 3), ScanAngleRank = rep(0L, 3), UserData = rep(0L, 3), PointSourceID = rep(0L, 3)
  ))
}
