# Runs treeX (https://github.com/anditockner/treeX) ground removal and stem detection on one LAS: extractVegetation() and
# clustSplit(TLS = TRUE). The stems are in <out>/<id>/<id>/trees_dbh.txt (x, y, z, id, cluster, randomCol, dbh in cm).
# One scan at a time: running three heavy jobs at once ran a 16 GB computer out of memory.
#
# Usage: Rscript benchmarks/treex_run.R <input.las> <out dir> <id>      (treeX installed in R_LIBS)
args <- commandArgs(TRUE)
las <- args[1]
out <- args[2]
id <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
setwd(out)
library(treeX)
extractVegetation(las, id, dirPath = paste0(out, "/"))
clustSplit(fileFinder = id, TLS = TRUE, nr_cores = 4, retainPointClouds = TRUE, dirPath = paste0(out, "/"))
