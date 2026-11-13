# Finds the first stage where IntELiMon's legacy spherical voxel path departs from production 1.2.1 on one scan: per_gap, the gaps
# layer, the 40 proportion layers, then the s_* metrics.
#
# Usage: Rscript benchmarks/sphere_diverge.R <scan.ptx> <IntELiMon_1_2_1.R> <production_helpers.R>

suppressMessages({
  library(nabor); library(dplyr); library(data.table); library(terra); library(rlas); library(lidR); library(geometry)
  library(sf); library(Morpho); library(e1071); library(IntELiMon)
})
args <- commandArgs(trailingOnly = TRUE)
ptx <- normalizePath(args[1], winslash = "/")
source(args[3])
load_production(args[2], c("lasdata", "lhead", "ptxToLas", "perGapFunc", "ptx.header", "getDist", "binRad", "toRast",
                           "toProportions",
                           "summarizeSpheres"))
binRes <- 1; tempPath2 <- file.path(tempdir(), "cyl.las"); tmp <- file.path(tempdir(), "t.las")
ptxToLas(ptx, tmp, lhead, 15)
dtm <- rasterize_terrain(classify_ground(readLAS(tmp), csf(TRUE, 0.5, .25, time_step = .65)), res = .25, pkg = "terra")

counts <- ptx_counts(ptx)
cat("grid rows x cols:", dim(counts$pulses), " header:", ptx.header(ptx)$row_res, "x", ptx.header(ptx)$col_res, "\n")
shape <- legacy_proportions(counts)

dat <- fread(ptx, skip = 10, header = FALSE)
colnames(dat)[1:4] <- c("x", "y", "z", "Intensity")
per_gap <- perGapFunc(dat)
radii <- 1:40
rs <- toRast(binRad(getDist(dat), radii), ptx.header(ptx), agg_factor = 10, radii)
rm(dat); invisible(gc())
prop <- toProportions(rs, radii)
p <- as.array(prop)
cat("per_gap production", per_gap$per_gap, "port", counts$per_gap, "\n")
cat("array dims production", dim(p), " port", dim(shape$prop), "\n")
cat("gaps identical:", identical(unname(shape$gaps), unname(p[, , 1] * 1)), "\n")
pp <- p[, , -1]
na_same <- identical(is.na(shape$prop), unname(is.na(pp)))
cat("proportion NA pattern identical:", na_same, " max difference:", max(abs(shape$prop - unname(pp)), na.rm = TRUE), "\n")
if (!na_same) {
  w <- which(is.na(shape$prop) != is.na(unname(pp)), arr.ind = TRUE)
  cat("cells with NA in one only:", nrow(w), "\n"); print(head(w)); print(table(w[, 3]))
  print(cbind(port = shape$prop[head(w)], production = pp[head(w)]))
}
a <- summarizeSpheres(prop, dtm, radii, 0.5, 15, 0.5, 1, 1.5, 2, 40)
b <- legacy_sphere_metrics(counts, dtm)
d <- unlist(a) - unlist(b)[names(unlist(a))]
cat(sprintf("s_* metrics: %d of %d exact\n", sum(d == 0, na.rm = TRUE), length(d)))
print(data.frame(production = unlist(a), port = unlist(b)[names(unlist(a))])[d != 0, ])
