# Converts a PTX to the 15 m LAS that production 1.2.1 analyses, using its own ptxToLas and header.
#
# Usage: Rscript benchmarks/ptx_to_las.R <input.ptx> <output.las> <IntELiMon_1_2_1.R> <production_helpers.R>

suppressMessages({library(dplyr); library(data.table); library(rlas); library(lidR)})
args <- commandArgs(trailingOnly = TRUE)
source(args[4])
production_las(args[3], args[1], args[2])
cat(sprintf("%s: %d points\n", basename(args[2]), npoints(readLAS(args[2]))))
