# Runs a production IntELiMon script unmodified on current packages.
# lidR 4.2.1 exports knn(), which masks nabor::knn and stops the script. A global knn takes
# precedence over attached packages, so the production file itself needs no edit. It is not
# needed under the production renv library (lidR 4.1.1).
#
# Usage: Rscript benchmarks/run_production.R <script.R> <input.ptx> <output_dir>

args <- commandArgs(trailingOnly = TRUE)
prod_script <- args[1]
if (packageVersion("lidR") >= "4.2.0") knn <- nabor::knn

# The production script reads its input and output paths from commandArgs(trailingOnly = TRUE)
commandArgs <- function(trailingOnly = FALSE) {
  if (trailingOnly) args[2:3] else base::commandArgs(FALSE)
}
source(prod_script, echo = FALSE)
cat("done\n")
