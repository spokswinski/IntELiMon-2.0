# Compares the fixed 5 cm noise filter with the range-adaptive filter by range band, on the production
# clipped cloud rebuilt from each PTX: points with all coordinates nonzero within 15 m horizontally.
# To show whether points rescued at range sit on real structure, it also reports how many have 5 neighbours
# within their threshold, rather than the 2 the filter needs.
#
# Usage: Rscript benchmarks/noise_filter.R <output.csv> <scan.ptx> [<scan.ptx> ...]

suppressMessages({library(IntELiMon); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
breaks <- c(0, 1, 2, 5, 10, 15, 20, 30, 40, Inf)
rows <- lapply(args[-1], function(path) {
  d <- fread(path, skip = 10, header = FALSE, select = 1:3, col.names = c("X", "Y", "Z"))
  d <- d[X != 0 & Y != 0 & Z != 0 & X^2 + Y^2 <= 15^2]
  xyz <- as.matrix(d)
  rm(d)
  t0 <- Sys.time()
  dist <- nabor::knn(xyz, k = 6L)$nn.dists
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  range <- sqrt(rowSums(xyz^2))
  fixed <- dist[, 3] < 0.05
  limit <- noise_threshold(range)
  adaptive <- dist[, 3] < limit
  support <- dist[, 6] < limit
  out <- data.table(band = cut(range, breaks, right = FALSE), fixed, adaptive, support)
  out <- out[, .(points = .N, removed_fixed = sum(!fixed), removed_adaptive = sum(!adaptive), rescued = sum(adaptive & !fixed),
                 newly_removed = sum(fixed & !adaptive), rescued_with_support = sum(adaptive & !fixed & support)),
             by = band][order(band)]
  out[, `:=`(scan = basename(path), max_z_fixed = max(xyz[fixed, 3]), max_z_adaptive = max(xyz[adaptive, 3]),
             knn_secs = secs)]
  out
})
fwrite(rbindlist(rows), args[1])
