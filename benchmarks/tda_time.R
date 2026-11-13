# Times one persistent homology run on one scan. Usage: Rscript benchmarks/tda_time.R <rds> <alpha|grid|rips> <size or count>
suppressMessages({library(TDA); library(data.table)})
a <- commandArgs(trailingOnly = TRUE)
method <- a[2]; v <- as.numeric(a[3])
p <- as.data.table(readRDS(a[1])$points)[, .(X, Y, Z)]
set.seed(1)
report <- function(n, secs, d) {
  counts <- table(d[, "dimension"])
  cat(sprintf("RESULT %s %s n=%d secs=%.1f features: %s\n", method, a[3], n, secs, paste(names(counts), counts, sep = ":",
                                                                                         collapse = " ")))
}
if (method == "alpha") {
  # One real point per voxel, since a regular lattice is a degenerate case for Delaunay. Size 0 keeps every point.
  x <- if (v > 0) as.matrix(unique(p[, c(.SD, .(i = floor(X / v), j = floor(Y / v), k = floor(Z / v)))],
                                   by = c("i", "j", "k"))[, .(X, Y, Z)]) else as.matrix(p)
  t0 <- Sys.time(); d <- alphaComplexDiag(x, maxdimension = 2)$diagram
  report(nrow(x), as.numeric(difftime(Sys.time(), t0, units = "secs")), d)
} else if (method == "grid") {
  i <- floor((p$X - min(p$X)) / v); j <- floor((p$Y - min(p$Y)) / v); k <- floor((p$Z - min(p$Z)) / v)
  dims <- c(max(i), max(j), max(k)) + 1
  arr <- array(0, dim = dims)
  counts <- data.table(i, j, k)[, .N, by = .(i, j, k)]
  arr[cbind(counts$i, counts$j, counts$k) + 1] <- log1p(counts$N)
  rm(p, i, j, k, counts); invisible(gc())
  t0 <- Sys.time(); d <- gridDiag(FUNvalues = arr, maxdimension = 2, sublevel = FALSE, location = FALSE)$diagram
  report(prod(dims), as.numeric(difftime(Sys.time(), t0, units = "secs")), d)
} else {
  x <- as.matrix(p[sample.int(.N, v)])
  t0 <- Sys.time(); d <- ripsDiag(x, maxdimension = 1, maxscale = 2)$diagram
  report(nrow(x), as.numeric(difftime(Sys.time(), t0, units = "secs")), d)
}
