# Runs production IntELiMon 1.2.1 unmodified on one PTX, then saves the three fuel layers it builds at the end of the fuel
# steps: fuelht (vegetation 0-3 m), hr0_10 (fuelht points with linearity over 0.8) and hr100_1000 (production's coarse woody
# debris filter). The production loop leaves these in the global environment after its last file, so nothing in production
# changes. Production's own outputs, including the metrics table, are written to <output_dir> as usual.
#
# Writes <layers_dir>/<scan>_<layer>.csv with X, Y, Z (height above ground, m), and <scan>_info.csv.
#
# Usage: Rscript benchmarks/mfbd_layers.R <IntELiMon_1_2_1.R> <input.ptx> <output_dir> <layers_dir>

args <- commandArgs(trailingOnly = TRUE)
prod_script <- args[1]
layers_dir <- args[4]
scan <- tools::file_path_sans_ext(basename(args[2]))
dir.create(layers_dir, showWarnings = FALSE, recursive = TRUE)
if (packageVersion("lidR") >= "4.2.0") knn <- nabor::knn
commandArgs <- function(trailingOnly = FALSE) {
  if (trailingOnly) args[2:3] else base::commandArgs(FALSE)
}
t0 <- Sys.time()
source(prod_script, echo = FALSE)
keep <- function(las) {
  if (is.null(las) || !nrow(las@data)) return(data.frame(X = numeric(), Y = numeric(), Z = numeric()))
  as.data.frame(las@data[, c("X", "Y", "Z")])
}
layers <- list(fuelht = keep(fuelht), hr0_10 = keep(lin2), hr100_1000 = keep(CWD))
for (name in names(layers)) data.table::fwrite(layers[[name]], file.path(layers_dir, paste0(scan, "_", name, ".csv")))
utils::write.csv(data.frame(scan = scan, nonocarea = nonocarea, secs = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
                 file.path(layers_dir, paste0(scan, "_info.csv")), row.names = FALSE)
cat(sprintf("layers saved: fuelht %d, hr0_10 %d, hr100_1000 %d points, %.0f s\n", nrow(keep(fuelht)), nrow(keep(lin2)),
            nrow(keep(CWD)),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
