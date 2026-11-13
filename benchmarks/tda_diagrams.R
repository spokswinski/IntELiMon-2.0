# Computes alpha complex persistence diagrams for each scan from arbor's thinned points, keeping one real point per voxel,
# since a regular lattice is a degenerate case for Delaunay. Two clouds are written per scan: all points, and points more than
# 0.5 m above ground. Finished diagrams are skipped.
#
# Usage: Rscript benchmarks/tda_diagrams.R <sweep_dir> <out_dir> [voxel size in m, default 0.1] [scan filter]

suppressMessages({library(TDA); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[2]
voxel <- if (length(args) > 2) as.numeric(args[3]) else 0.1
filter <- if (length(args) > 3) args[4] else "."
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

one_per_voxel <- function(p) {
  unique(p[, c(.SD, .(i = floor(X / voxel), j = floor(Y / voxel), k = floor(Z / voxel)))], by = c("i", "j", "k"))[, .(X, Y, Z)]
}

for (d in grep(filter, list.dirs(args[1], recursive = FALSE), value = TRUE)) {
  scan <- basename(d)
  points <- as.data.table(readRDS(file.path(d, "default.rds"))$points)
  for (cloud in c("all", "above")) {
    out <- file.path(out_dir, sprintf("%s_%s.csv", scan, cloud))
    if (file.exists(out)) next
    x <- one_per_voxel(if (cloud == "above") points[!is.na(hag) & hag > 0.5] else points)
    t0 <- Sys.time()
    diagram <- alphaComplexDiag(as.matrix(x), maxdimension = 2)$diagram
    fwrite(data.table(dimension = diagram[, 1], birth = diagram[, 2], death = diagram[, 3]), out)
    cat(sprintf("%s %s %d points %.0f s, %d not finite\n", scan, cloud, nrow(x),
                as.numeric(difftime(Sys.time(), t0, units = "secs")), sum(!is.finite(diagram[, 3]))))
  }
}
