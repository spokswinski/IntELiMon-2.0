# Runs arbor as far as tree instances and saves the labelled points. arbor needs lidR >= 4.2.2 and
# production is locked to 4.1.1, so this runs in its own library and arbor_own_dbh.R reads the result.
#
# Usage: Rscript benchmarks/arbor_export.R <input.las> <output.rds>

suppressMessages({library(lidR); library(arbor); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
params <- arbor_parameters_default

t0 <- Sys.time()
las <- readTLSLAS(args[1], select = "xyz")
las <- hybrid_homogeneization(las)
las <- segment_ground(las, params)
las <- wood_likelihood(las, params)
las <- segment_semantic(las, params)
seeds <- find_seeds(las, params)
las <- segment_instance(las, seeds, params)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

points <- las@data[, .(X, Y, Z, hag, treeID, foliage)]
# arbor's own inventory, including its allometric DBH where it has no direct measurement
qsm <- qsf(filter_poi(las, treeID > 0), min_height = 2)
trees <- as.data.table(qsm_dbh(qsm))
stats <- as.data.table(qsm_stats(qsm))
saveRDS(list(points = points, trees = trees, stats = stats, secs = secs, arbor = as.character(packageVersion("arbor")),
             lidR = as.character(packageVersion("lidR"))), args[2])
cat(sprintf("arbor %s: %d points, %d instances, %.1f s\n", packageVersion("arbor"), nrow(points),
            uniqueN(points[treeID > 0]$treeID), secs))
