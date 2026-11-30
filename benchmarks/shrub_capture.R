# Saves what the shrub step sees, for the grid shrub prototype (benchmarks/shrub_grid.R). It writes a copy of the pipeline
# script with save lines added, and runs it. The tracked script is not changed. Per scan, <out_dir>/capture/<scan>.rds has:
#   under    every non-stem point from 0 to 3 m above ground, ground returns included, with invStem TRUE on the stem points
#            of every stem in the combined inventory (TreeLS leaves the points of arbor-only stems in)
#   current  the points that enter the lidR shrub search, with its treeID and Classification (21 is shrub)
#
# Usage: Rscript benchmarks/shrub_capture.R <input_file or input_dir> <out_dir>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
script <- readLines("scripts/IntELiMon_2_0_0.R")

insert_after <- function(lines, pattern, new) {
  i <- grep(pattern, lines, fixed = TRUE)
  stopifnot(length(i) == 1)
  append(lines, new, after = i)
}

script <- insert_after(script, "stemInv <- tls_stem_inventory(", c(
  "        las_norm@data[, invStem := stemInv$points$stem_id > 0L]"))
script <- insert_after(script, "veght0to3m <- filter_poi(justfuels, Z > 0L, Z < 3L)", c(
  "      capUnder <- veght0to3m@data[, .(X, Y, Z, ground = Classification == 2L, invStem)]"))
script <- insert_after(script, "veght2@data[treeID < 200, Classification := 21]", c(
  "      dir.create(file.path(outDir, \"capture\"), showWarnings = FALSE)",
  "      saveRDS(list(under = capUnder, current = veght2@data[, .(X, Y, Z, treeID, Classification)]),",
  "        file.path(outDir, \"capture\", paste0(filename, \".rds\")), compress = FALSE)",
  "      rm(capUnder)"))
# The point cloud files are not needed, and would not take the added column
script <- sub("writeLasFiles <- TRUE ", "writeLasFiles <- FALSE", script, fixed = TRUE)
stopifnot(any(grepl("writeLasFiles <- FALSE", script, fixed = TRUE)))

copy <- file.path(tempdir(), "IntELiMon_capture.R")
writeLines(script, copy)
status <- system2(file.path(R.home("bin"), "Rscript"), c(shQuote(copy), shQuote(args[1]), shQuote(args[2])))
quit(save = "no", status = status)
