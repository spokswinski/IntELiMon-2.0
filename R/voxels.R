#' Spherical voxels with measured geometry and uncertainty
#'
#' Each voxel is one scan cell and one range shell, placed by the measured direction of the cell.
#' Pulses are followed outward: a voxel's `entering` count is the pulses that reached it, and `hits` is
#' those that returned from it.
#'
#' A pulse with no return passes through every shell only if it points at or above the horizon. Below
#' the horizon it should have reached the ground, so its return was lost and it says nothing about
#' the voxels on its path. That also leaves rows outside the scanner's field of view with no evidence,
#' rather than reading as empty space.
#'
#' Plant area density follows Beer-Lambert over the radial path through the voxel,
#' `-log(1 - p) / (g * dr)`, with `p` the intercept probability and `g` the projection coefficient.
#' A voxel where every entering pulse returned uses `p = (entering + 0.5) / (entering + 1)` to stay
#' finite. This is a first estimate and has not been validated against field leaf area.
#'
#' @param x A `ptx_counts` object.
#' @param dtm Terrain model as a `SpatRaster`, in scanner coordinates.
#' @param clip_radius Plot radius in metres.
#' @param min_pulses Fewest entering pulses for a voxel to count as observed.
#' @param g Projection coefficient. 0.5 assumes randomly oriented plant surfaces.
#' @param ci Width of the credible interval on the intercept probability.
#' @param ground_tolerance A voxel coming within this height of the terrain along its radial path has
#'   status `"ground"`, in metres.
#' @return A `data.table` with one row per voxel in the plot cylinder and above ground. `status` is
#'   `"observed"`, `"low_evidence"`, `"unobserved"` or `"ground"`.
#' @export
sphere_voxels <- function(x, dtm, clip_radius = 15, min_pulses = 5L, g = 0.5, ci = 0.95, ground_tolerance = 0.1) {
  grid <- scan_grid(x)
  dirs <- cell_directions(x, grid)
  n_row_cell <- nrow(x$pulses)
  n_col_cell <- ncol(x$pulses)
  dr <- x$bin_res
  no_return <- x$pulses - x$returns
  reaching <- x$returns + no_return * (dirs$uz >= 0)
  # Grids can hold more columns than one rotation. Those with no returns at all did not fire.
  fired <- as.vector(tapply(x$col_returns > 0, (seq_len(x$n_col) - 1L) %/% x$agg_factor, any))
  cell_fired <- matrix(fired, n_row_cell, n_col_cell, byrow = TRUE)

  # Solid angle from the measured steps, scaled down for short cells at the end of the grid
  cell_share <- x$pulses / x$agg_factor^2
  step_az <- abs(grid$az_step) * x$agg_factor * pi / 180
  half_el <- abs(grid$el_step) * x$agg_factor * pi / 360
  band <- abs(sin(dirs$grid_el + half_el) - sin(dirs$grid_el - half_el))
  solid_angle <- step_az * matrix(band, n_row_cell, n_col_cell) * cell_share

  cumulative <- matrix(0L, n_row_cell, n_col_cell)
  shells <- vector("list", x$n_bins)
  for (shell in seq_len(x$n_bins)) {
    r <- (shell - 0.5) * dr
    hits <- x$hits[, , shell]
    keep <- which(cell_fired & (r * dirs$ux)^2 + (r * dirs$uy)^2 <= clip_radius^2)
    if (length(keep)) {
      r_in <- (shell - 1) * dr
      r_out <- shell * dr
      shells[[shell]] <- data.table::data.table(
        row = as.integer((keep - 1L) %% n_row_cell) + 1L, col = as.integer((keep - 1L) %/% n_row_cell) + 1L,
        shell = shell, X = r * dirs$ux[keep], Y = r * dirs$uy[keep], Z = r * dirs$uz[keep],
        entering = reaching[keep] - cumulative[keep], hits = hits[keep],
        volume = solid_angle[keep] * (r_out^3 - r_in^3) / 3
      )
    }
    cumulative <- cumulative + hits
  }
  voxels <- data.table::rbindlist(shells)
  rm(shells)

  surface <- terrain_surface(dtm)
  voxels[, hag := Z - terrain_height(surface, X, Y)]
  voxels <- voxels[hag > 0]
  # A voxel reaching the terrain collects ground returns, which are not vegetation. Pulses in a cell
  # reach the ground at different ranges, so test the lowest ray of the cell at both shell faces.
  voxels[, crosses_ground := hag <= ground_tolerance]
  r_mid <- (voxels$shell - 0.5) * dr
  low <- which(voxels$hag <= dr + 1 + r_mid * sin(half_el) * 2)
  low_el <- asin(voxels$Z[low] / r_mid[low]) - half_el
  for (face in c(-0.5, 0.5)) {
    r_face <- r_mid[low] + face * dr
    scale <- r_face / r_mid[low]
    face_hag <- r_face * sin(low_el) - terrain_height(surface, voxels$X[low] * scale, voxels$Y[low] * scale)
    data.table::set(voxels, low, "crosses_ground", voxels$crosses_ground[low] | face_hag <= ground_tolerance)
  }
  # Hits can exceed the pulses counted as entering where no-return pulses were set aside
  voxels[entering < 0L, entering := 0L]
  voxels[, status := data.table::fcase(
    crosses_ground, "ground",
    entering >= min_pulses, "observed",
    entering > 0L, "low_evidence",
    default = "unobserved"
  )]
  voxels[, crosses_ground := NULL]
  voxels[, p := data.table::fifelse(entering > 0L, pmin(hits / entering, 1), NA_real_)]
  tail <- (1 - ci) / 2
  voxels[entering > 0L, c("p_lo", "p_hi") := {
    misses <- pmax(entering[1] - hits[1], 0L)
    list(stats::qbeta(tail, hits[1] + 0.5, misses + 0.5), stats::qbeta(1 - tail, hits[1] + 0.5, misses + 0.5))
  }, by = .(hits, entering)]
  voxels[, pad := {
    finite_p <- data.table::fifelse(hits >= entering & entering > 0L, (entering + 0.5) / (entering + 1), p)
    -log(1 - finite_p) / (g * dr)
  }]
  voxels[]
}

# Terrain as a plain matrix, with gaps at the raster's edge filled from neighbouring cells
terrain_surface <- function(dtm) {
  for (pass in 1:2) dtm <- terra::focal(dtm, w = 5, fun = "mean", na.policy = "only", na.rm = TRUE)
  values <- terra::as.matrix(dtm, wide = TRUE)
  values[is.na(values)] <- stats::median(values, na.rm = TRUE)
  list(values = values, xmin = terra::xmin(dtm), ymax = terra::ymax(dtm), res = terra::res(dtm))
}

# Bilinear terrain height. Points beyond the outer cell centres take the nearest edge value.
terrain_height <- function(surface, x, y) {
  col <- pmin(pmax((x - surface$xmin) / surface$res[1] + 0.5, 1), ncol(surface$values))
  row <- pmin(pmax((surface$ymax - y) / surface$res[2] + 0.5, 1), nrow(surface$values))
  col0 <- pmin(floor(col), ncol(surface$values) - 1L)
  row0 <- pmin(floor(row), nrow(surface$values) - 1L)
  fx <- col - col0
  fy <- row - row0
  (1 - fy) * ((1 - fx) * surface$values[cbind(row0, col0)] + fx * surface$values[cbind(row0, col0 + 1L)]) +
    fy * ((1 - fx) * surface$values[cbind(row0 + 1L, col0)] + fx * surface$values[cbind(row0 + 1L, col0 + 1L)])
}

# Weighted mean, standard deviation, skewness and excess kurtosis. 0 where undefined, so that metrics
# stay usable as model inputs.
weighted_moments <- function(x, w) {
  if (!length(x)) return(list(mean = 0, sd = 0, skewness = 0, kurtosis = 0))
  w <- w / sum(w)
  centre <- sum(w * x)
  m2 <- sum(w * (x - centre)^2)
  if (m2 <= 0) return(list(mean = centre, sd = 0, skewness = 0, kurtosis = 0))
  list(mean = centre, sd = sqrt(m2), skewness = sum(w * (x - centre)^3) / m2^1.5,
       kurtosis = sum(w * (x - centre)^4) / m2^2 - 3)
}

#' Plot metrics from spherical voxels
#'
#' Every value is weighted by true voxel volume, and voxels with status `"ground"` are left out and
#' reported as `ground_excluded_per`. `unobserved_per`, `empty_per` and `occupied_per` are shares of
#' the remaining volume and sum to 100. `p_mn`, `pad_mn` and `ci_width` use observed voxels only.
#' `pai` adds mean plant area density over 0.5 m layers. Every value is finite, so all can be model
#' inputs: a stratum with no observed voxels reads 100 for `unobserved_per`, 1 for `ci_width`, and 0 for
#' the rest.
#'
#' `prop_mn`, `prop_sd`, `prop_sk` and `prop_ku` describe the intercept proportion, from 0 to 1, of
#' observed voxels that have hits. This is what the descriptions of the legacy `s_*_prop_*` metrics
#' state, which those metrics do not compute because of a filter error.
#'
#' @param voxels Result of [sphere_voxels()].
#' @param breaks Upper limit of each height stratum in metres above ground.
#' @param dz Layer thickness for `pai`, in metres.
#' @return A one-row `data.table` of `sv_*` metrics.
#' @export
summarize_voxels <- function(voxels, breaks = c(0.5, 1, 1.5, 2, 40), dz = 0.5) {
  one_stratum <- function(all_voxels, label) {
    v <- all_voxels[status != "ground"]
    total <- sum(v$volume)
    seen <- v[status == "observed"]
    with_hits <- seen[hits > 0L]
    shape <- weighted_moments(with_hits$p, with_hits$volume)
    layer <- seen[, .(pad = stats::weighted.mean(pad, volume)), by = .(layer = ceiling(hag / dz))]
    # No usable volume means nothing was observed, and no evidence means the widest possible interval
    has_volume <- total > 0
    has_seen <- nrow(seen) > 0
    out <- list(
      volume_m3 = total,
      ground_excluded_per = if (nrow(all_voxels)) (1 - total / sum(all_voxels$volume)) * 100 else 0,
      unobserved_per = if (has_volume) sum(v$volume[v$status != "observed"]) / total * 100 else 100,
      empty_per = if (has_volume) sum(seen$volume[seen$hits == 0L]) / total * 100 else 0,
      occupied_per = if (has_volume) sum(seen$volume[seen$hits > 0L]) / total * 100 else 0,
      p_mn = if (has_seen) stats::weighted.mean(seen$p, seen$volume) else 0,
      prop_mn = shape$mean, prop_sd = shape$sd, prop_sk = shape$skewness, prop_ku = shape$kurtosis,
      pad_mn = if (has_seen) stats::weighted.mean(seen$pad, seen$volume) else 0,
      pai = sum(layer$pad) * dz,
      ci_width = if (has_seen) stats::weighted.mean(seen$p_hi - seen$p_lo, seen$volume) else 1,
      entering_median = if (has_seen) stats::median(seen$entering) else 0
    )
    names(out) <- paste0("sv_", label, "_", names(out))
    out
  }
  lower <- c(0, breaks[-length(breaks)])
  parts <- c(list(one_stratum(voxels[hag <= breaks[length(breaks)]], "all")),
             lapply(seq_along(breaks), function(i) {
               one_stratum(voxels[hag > lower[i] & hag <= breaks[i]], paste0("l", i))
             }))
  data.table::as.data.table(unlist(parts, recursive = FALSE))
}

#' Write the voxel grid as a product
#'
#' Coordinates, heights and volumes are rounded to 3 decimals, and probabilities and densities to 4.
#'
#' @param voxels Result of [sphere_voxels()].
#' @param path Output file. A `.gz` name compresses it.
#' @export
write_voxels <- function(voxels, path) {
  out <- data.table::copy(voxels)
  for (column in c("X", "Y", "Z", "hag", "volume")) data.table::set(out, j = column, value = round(out[[column]], 3))
  for (column in c("p", "p_lo", "p_hi", "pad")) data.table::set(out, j = column, value = round(out[[column]], 4))
  data.table::fwrite(out, path, compress = if (grepl("[.]gz$", path)) "gzip" else "none")
  invisible(path)
}
