# Runs production 1.2.1's stem chain, noise test, box counts and fuel point metrics through the package's C++ on raw LAS files
# written by the production script (outDir/las), from a chosen library, so the package can be a copy built with bounds checking
# on:
#
#   PKG_CPPFLAGS = -UNDEBUG -D_GLIBCXX_ASSERTIONS      (in src/Makevars and src/Makevars.win of the copy)
#
# With those flags an out-of-range std::vector index, or a failed Eigen or libnabo assertion, stops the process every time instead
# of corrupting memory now and then, so a scan that finishes made no such access. One process per scan is best (see
# stem_bounds_check_run.sh): an abort then costs only that scan. Each finished scan appends a row to the results file.
#
# Usage: Rscript benchmarks/stem_bounds_check.R <library> <las file> <results.csv> [threads]

args <- commandArgs(trailingOnly = TRUE)
.libPaths(c(args[1], .libPaths()))
suppressMessages({library(lidR); library(data.table); library(IntELiMon)})
threads <- if (length(args) > 3) as.integer(args[4]) else get_lidr_threads()
set_lidr_threads(threads)
f <- args[2]
set.seed(1)

las <- readLAS(f)
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
rm(las)
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
# Both noise tests and the box counts run, so the grid steps are covered as well; they must agree
lengths <- c(0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2)
box <- IntELiMon:::.tls_voxel_counts(lasCls$X, lasCls$Y, lasCls$Z, lengths, threads)
keep <- IntELiMon:::.nn_within_keep(lasCls$X, lasCls$Y, lasCls$Z, 2L, 0.05, threads)
stopifnot(identical(keep, IntELiMon:::nn_keep(lasCls$X, lasCls$Y, lasCls$Z, 2L, 0.05, threads)), all(box > 0))
lasCls <- filter_poi(lasCls, keep)
rm(keep)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(lasCls)
thin <- tls_voxel_sample(las_norm, 0.02)
stems <- tls_point_metrics(thin, 25, IntELiMon:::TLS_POINT_METRICS[c(16, 11)], threads)
stems <- filter_poi(stems, Verticality > 80, Verticality < 95)
stems <- filter_poi(stems, Eigentropy < .03)
map <- tls_tree_map(stems, min_h = 2, max_h = 4, min_votes = 1)
trees <- 0L; stem_points <- 0L
if (object.size(map) > 20000L) {
  las_norm <- tls_tree_points(las_norm, map)
  las_norm <- tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  inv <- tls_inventory(las_norm)
  trees <- nrow(inv); stem_points <- sum(las_norm$Stem)
}
# The fuel metrics production computes on the 0 to 3 m points
veg <- tls_point_metrics(filter_poi(las_norm, Z > 0L, Z < 3L), 25, c(6, 7, 17, 16, 22), threads)
stopifnot(!anyNA(veg$Linearity))
row <- data.table(scan = sub("\\.las$", "", basename(f)), library = basename(args[1]), threads = threads, trees = trees,
                  stem_points = stem_points, finished = TRUE)
fwrite(row, args[3], append = file.exists(args[3]))
cat(row$scan, "finished:", trees, "trees,", stem_points, "stem points\n")
