# Computes TreeLS point metrics on one LAS with the IntELiMon build in a given library and saves them, or compares two saved
# results, so two builds of the package can be checked against each other. All 34 metrics are computed on every nth point's
# neighbourhood set (the lower half of the cloud, thinned to keep the file small), and the production fuel set (metrics 6, 7, 17,
# 16, 22) is timed on the whole lower half.
#
# Usage: Rscript benchmarks/point_metrics_compare.R run <library> <las file> <out.rds> [threads]
#        Rscript benchmarks/point_metrics_compare.R compare <a.rds> <b.rds>

args <- commandArgs(trailingOnly = TRUE)
if (args[1] == "compare") {
  a <- readRDS(args[2]); b <- readRDS(args[3])
  same <- vapply(names(a$metrics), function(v) identical(a$metrics[[v]], b$metrics[[v]]), logical(1))
  cat(sprintf("%d points, %d of %d metric columns identical; fuel set identical: %s\n", nrow(a$metrics), sum(same), length(same),
              identical(a$fuel, b$fuel)))
  cat(sprintf("fuel set on %d points: %.2f s and %.2f s\n", a$n_fuel, a$secs, b$secs))
  if (!all(same)) print(names(same)[!same])
} else {
  .libPaths(c(args[2], .libPaths()))
  suppressMessages({
    library(lidR); library(data.table); library(IntELiMon)
  })
  threads <- if (length(args) > 4) as.integer(args[5]) else get_lidr_threads()
  d <- readLAS(args[3], select = "xyz")@data
  d <- d[Z < stats::quantile(Z, 0.5)]
  low <- suppressMessages(LAS(d))
  t0 <- Sys.time()
  fuel <- tls_point_metrics(low, 25, c(6, 7, 17, 16, 22), threads = threads)@data
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  some <- suppressMessages(LAS(d[seq(1, nrow(d), by = 4)]))
  metrics <- tls_point_metrics(some, 25, seq_along(IntELiMon:::TLS_POINT_METRICS), threads = threads)@data
  saveRDS(list(metrics = metrics, fuel = fuel[seq(1, nrow(fuel), by = 3)], n_fuel = nrow(fuel), secs = secs), args[4])
  cat(sprintf("%s: fuel set on %d points in %.2f s with %d threads\n", basename(args[2]), nrow(fuel), secs, threads))
}
