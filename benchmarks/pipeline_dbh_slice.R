# Writes the points at stem height (1.05 to 1.55 m above ground) of each scan of a pipeline run, for turning a field stem map onto
# the scan in benchmarks/pipeline_field_score.py. They come from the normalised cloud in las/<scan>_stems.las, so they do not
# depend on any stem the pipeline found.
#
# Usage: Rscript benchmarks/pipeline_dbh_slice.R <pipeline run dir> <out dir>
suppressMessages(library(lidR))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
for (f in list.files(file.path(args[1], "las"), pattern = "_stems[.]las$", full.names = TRUE)) {
  scan <- sub("_stems[.]las$", "", basename(f))
  las <- readLAS(f, select = "xyz", filter = "-keep_z 1.05 1.55")
  write.csv(las@data[, c("X", "Y")], file.path(args[2], paste0(scan, "_slice.csv")), row.names = FALSE)
  cat(scan, nrow(las@data), "points\n")
}
