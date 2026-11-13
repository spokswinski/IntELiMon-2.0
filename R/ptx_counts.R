#' Count pulses and hits per spherical voxel from a PTX file
#'
#' Reads the file once and keeps only per-cell counts. A cell is `agg_factor` x `agg_factor` adjacent
#' pulses of the scan grid, and a shell is a range bin of width `bin_res` metres from the scanner.
#'
#' @param path PTX file.
#' @param agg_factor Pulses per cell along each grid axis.
#' @param bin_res Shell width in metres.
#' @param max_range Outer limit of the last shell in metres. Returns beyond it pass through every shell.
#' @return A `ptx_counts` list. `pulses` and `returns` are \[row, column\] matrices and `hits` a
#'   \[row, column, shell\] array, all in scan order, so row 1 holds the first pulses of each column.
#' @export
ptx_counts <- function(path, agg_factor = 10L, bin_res = 1, max_range = 40) {
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  n_bins <- as.integer(round(max_range / bin_res))
  counts <- ptx_counts_cpp(path, as.integer(agg_factor), bin_res, n_bins)
  counts$path <- path
  counts$agg_factor <- as.integer(agg_factor)
  counts$bin_res <- bin_res
  counts$n_bins <- n_bins
  # As production perGapFunc: pulses with no return over all pulses, times 100, so the value matches to the last bit
  pulses <- sum(as.numeric(counts$pulses))
  counts$per_gap <- ((pulses - sum(as.numeric(counts$returns))) / pulses) * 100
  counts$identity_transform <- isTRUE(all.equal(counts$transform, diag(4), check.attributes = FALSE))
  class(counts) <- "ptx_counts"
  counts
}

# Weighted line fit that drops residual outliers, such as stray points in nearly empty rows.
robust_line <- function(index, value, weight, rounds = 6L, cutoff = 4) {
  keep <- rep(TRUE, length(index))
  for (i in seq_len(rounds)) {
    fit <- stats::lm.wfit(cbind(1, index[keep]), value[keep], weight[keep])
    coefs <- fit$coefficients
    residuals <- value - (coefs[[1]] + coefs[[2]] * index)
    scale <- max(1.4826 * stats::median(abs(residuals[keep])), 1e-3)
    keep <- abs(residuals) < cutoff * scale
  }
  list(intercept = coefs[[1]], slope = coefs[[2]], scale = scale)
}

wrap_degrees <- function(x) (x + 180) %% 360 - 180

# Rows and columns with fewer returns than this hold too few points to trust their mean direction
min_row_returns <- function(x) ceiling(0.01 * x$n_col)
min_col_returns <- function(x) ceiling(0.02 * x$n_row)

#' Measure the angular grid of a scan
#'
#' Scanners and export settings differ in azimuth direction, azimuth start and elevation range, so the
#' grid is fitted from returned points rather than assumed.
#'
#' @param x A `ptx_counts` object.
#' @return A list of intercepts and slopes in degrees: elevation against row and azimuth against
#'   column, both from a 0-based index, with the residual scale of each fit.
#' @export
scan_grid <- function(x) {
  rows <- which(x$row_returns >= min_row_returns(x))
  if (length(rows) < 10L) stop("Too few returned points to measure the elevation grid")
  elevation <- x$row_elevation[rows] / x$row_returns[rows] * 180 / pi
  el <- robust_line(rows - 1, elevation, x$row_returns[rows])

  cols <- which(x$col_returns >= min_col_returns(x))
  if (length(cols) < 10L) stop("Too few returned points to measure the azimuth grid")
  azimuth <- atan2(x$col_uy[cols], x$col_ux[cols]) * 180 / pi
  # Step from wrapped differences over a span of columns, which unwrapping noisy columns cannot break
  lag <- min(50L, length(cols) %/% 4L)
  ahead <- seq_len(length(cols) - lag)
  step <- stats::median(wrap_degrees(azimuth[ahead + lag] - azimuth[ahead]) / (cols[ahead + lag] - cols[ahead]))
  angle <- (azimuth - step * (cols - 1)) * pi / 180
  phase <- atan2(mean(sin(angle)), mean(cos(angle))) * 180 / pi
  az <- robust_line(cols - 1, wrap_degrees(azimuth - phase - step * (cols - 1)), x$col_returns[cols])

  list(el_row0 = el$intercept, el_step = el$slope, el_scale = el$scale,
       az_col0 = wrap_degrees(phase + az$intercept), az_step = step + az$slope, az_scale = az$scale)
}

#' Direction of each scan cell
#'
#' Cells with enough returns use the mean direction of their points. Other cells, usually open sky,
#' take azimuth from their column's points and elevation from the fitted grid in [scan_grid()].
#'
#' @param x A `ptx_counts` object.
#' @param grid Result of [scan_grid()].
#' @param min_returns Fewest returns in a cell to use its measured direction.
#' @return A list of \[row, column\] matrices `ux`, `uy` and `uz`, with `measured` flagging cells that
#'   used their own points.
#' @export
cell_directions <- function(x, grid = scan_grid(x), min_returns = 5L) {
  n_row_cell <- nrow(x$pulses)
  n_col_cell <- ncol(x$pulses)
  agg <- x$agg_factor
  mid_row <- (pmin(seq_len(n_row_cell) * agg, x$n_row) + (seq_len(n_row_cell) - 1) * agg - 1) / 2
  mid_col <- (pmin(seq_len(n_col_cell) * agg, x$n_col) + (seq_len(n_col_cell) - 1) * agg - 1) / 2
  el <- (grid$el_row0 + grid$el_step * mid_row) * pi / 180
  az <- (grid$az_col0 + grid$az_step * mid_col) * pi / 180
  # Azimuth from the column's own points where it has them, which follows the grid more closely
  cell_col <- (seq_len(x$n_col) - 1L) %/% agg + 1L
  col_used <- x$col_returns >= min_col_returns(x)
  sum_uy <- tapply(x$col_uy * col_used, cell_col, sum)
  sum_ux <- tapply(x$col_ux * col_used, cell_col, sum)
  has_points <- tapply(col_used, cell_col, any)
  az[has_points] <- atan2(sum_uy, sum_ux)[has_points]
  ux <- outer(cos(el), cos(az))
  uy <- outer(cos(el), sin(az))
  uz <- matrix(sin(el), n_row_cell, n_col_cell)

  measured <- x$returns >= min_returns
  length_sum <- sqrt(rowSums(x$cell_unit^2))
  ux[measured] <- (x$cell_unit[, 1] / length_sum)[measured]
  uy[measured] <- (x$cell_unit[, 2] / length_sum)[measured]
  uz[measured] <- (x$cell_unit[, 3] / length_sum)[measured]
  list(ux = ux, uy = uy, uz = uz, measured = measured, grid_el = el)
}

#' Ray length statistics by polar angle band
#'
#' An occlusion measure over the whole scan, with no plot clip: how far rays travel in each direction
#' before something stops them. Polar angle runs from 0 at the zenith, through 90 at the horizon.
#'
#' Statistics describe rays with returns. A band with too few returns has nothing stopping its rays, so
#' its lengths read as the scan's farthest return and its standard deviation as 0. Every value is
#' finite, so all can be model inputs. Each degree of elevation is weighted by its cosine, because equal
#' rows of the scan grid cover less of the sphere toward the zenith and nadir. Columns with no returns at
#' all did not fire, as on grids holding more columns than one rotation, so they are not counted.
#'
#' @param x A `ptx_counts` object.
#' @param breaks Band limits in degrees of polar angle. The last band is open-ended.
#' @param grid Result of [scan_grid()].
#' @param min_return_per Below this percent of rays with returns, a band counts as having no returns,
#'   because its statistics would rest on stray points.
#' @return A one-row `data.table` with `pl_max_distance`, the farthest return in the scan, and for each
#'   band `ret_mean`, `ret_sd`, `ret_mode`, `ret_min` and `ret_max` in metres, where `mode` has 0.1 m
#'   resolution, and `return_per`, the percent of rays with returns. The open-ended band has no
#'   `return_per`, because how far it extends depends on the scanner's field of view.
#' @export
pulse_length_metrics <- function(x, breaks = c(0, 30, 60, 90, 120, 180), grid = scan_grid(x), min_return_per = 0.1) {
  cap <- x$max_distance
  n_bins <- length(x$el_returns)
  elevation <- seq_len(n_bins) - 0.5 - n_bins / 2
  polar <- 90 - elevation
  weight <- cos(elevation * pi / 180)

  row_el <- grid$el_row0 + grid$el_step * (seq_len(x$n_row) - 1)
  row_bin <- pmin(pmax(floor(row_el + n_bins / 2), 0), n_bins - 1) + 1
  no_return <- as.numeric(tapply(sum(x$col_returns > 0) - x$row_returns, factor(row_bin, levels = seq_len(n_bins)), sum))
  no_return[is.na(no_return)] <- 0

  out <- list(pl_max_distance = cap)
  last <- length(breaks) - 1L
  for (i in seq_len(last)) {
    sel <- which(polar >= breaks[i] & polar < breaks[i + 1L])
    name <- paste0("pl_", breaks[i], "_", if (i == last) "up" else breaks[i + 1L], "_")
    n <- sum(weight[sel] * x$el_returns[sel])
    rays <- sum(weight[sel] * (x$el_returns[sel] + no_return[sel]))
    return_per <- if (rays > 0) n / rays * 100 else 0
    if (n > 0 && return_per >= min_return_per) {
      seen <- sel[x$el_returns[sel] > 0]
      ret_mean <- sum(weight[sel] * x$el_sum[sel]) / n
      hist <- as.vector(x$length_hist[, sel, drop = FALSE] %*% weight[sel])
      stats <- c(ret_mean, sqrt(max(sum(weight[sel] * x$el_sum2[sel]) / n - ret_mean^2, 0)),
                 (which.max(hist) - 0.5) * x$length_res, min(x$el_min[seen]), max(x$el_max[seen]))
    } else {
      stats <- c(cap, 0, cap, cap, cap)
    }
    out[paste0(name, "ret_", c("mean", "sd", "mode", "min", "max"))] <- as.list(stats)
    if (i < last) out[[paste0(name, "return_per")]] <- return_per
  }
  data.table::as.data.table(out)
}
