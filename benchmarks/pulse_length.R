# Ray length statistics by polar angle band on a set of PTX scans, with checks on the ray limit: the
# farthest return in the scan against high percentiles, and scanner height from steep downward rays.
#
# Usage: Rscript benchmarks/pulse_length.R <output.csv> <scan.ptx> [<scan.ptx> ...]

suppressMessages({library(IntELiMon); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
rows <- lapply(args[-1], function(path) {
  x <- ptx_counts(path)
  grid <- scan_grid(x)
  m <- pulse_length_metrics(x, grid = grid)
  shared <- pulse_length_metrics(x, breaks = c(120, 135, 180), grid = grid)[, .(pl_120_135_ret_mean, pl_120_135_ret_sd,
                                                                                pl_120_135_return_per)]
  by_length <- rowSums(x$length_hist)
  share <- cumsum(by_length) / sum(by_length)
  length_at <- function(q) (which(share >= q)[1] - 0.5) * x$length_res
  el <- seq_along(x$el_returns) - 0.5 - length(x$el_returns) / 2
  steep <- el > -45 & el < -30 & x$el_returns > 0
  height <- stats::median(-x$el_sum[steep] / x$el_returns[steep] * sin(el[steep] * pi / 180))
  data.table(scan = basename(path), n_col = x$n_col, unfired_columns = sum(x$col_returns == 0),
             lowest_el = min(el[x$el_returns >= 100]),
             highest_el = max(el[x$el_returns >= 100]), height_est = height, max_distance = x$max_distance,
             returns_over_100m = sum(by_length[(100 / x$length_res):length(by_length)]),
             p99 = length_at(0.99), p999 = length_at(0.999), p9999 = length_at(0.9999), shared, m)
})
fwrite(rbindlist(rows, fill = TRUE), args[1])
