# Runs the production script with only its noise filter threshold made range-adaptive, to show which metrics
# the filter affects. Run on the production locked packages.
#
# Usage: Rscript benchmarks/run_production_filter.R <script.R> <input.ptx> <output_dir>

args <- commandArgs(trailingOnly = TRUE)
src <- paste(readLines(args[1], warn = FALSE), collapse = "\n")
# nnFilter2 comes first in the script, and sub() changes only the first match, leaving nnFilter3 alone
fixed <- "keep = keep & rnn[,i] < d"
if (!grepl(fixed, src, fixed = TRUE)) stop("Filter line not found")
adaptive <- paste0("keep = keep & rnn[,i] < d * (0.00225 + 0.0004 * sqrt(las@data$X^2 + las@data$Y^2 + las@data$Z^2)) / ",
                   "(0.00225 + 0.0004 * 5)")
src <- sub(fixed, adaptive, src, fixed = TRUE)
script_args <- args[2:3]
commandArgs <- function(trailingOnly = FALSE) {
  if (trailingOnly) script_args else c("R", "", "", "--file=IntELiMon_1_2_1.R")
}
eval(parse(text = src), envir = globalenv())
cat("done\n")
