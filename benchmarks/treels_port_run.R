# Runs production 1.2.1's stem, canopy and fuel steps on one scan, with TreeLS (mode "treels") or with IntELiMon's port of TreeLS
# (mode "port"), and writes the production metrics and inventory, so the two can be compared scan by scan. Both modes set the same
# seed before the stem steps. Run each mode as its own process, since TreeLS's stem step can crash R natively.
#
# Usage: Rscript benchmarks/treels_port_run.R <input.las> <IntELiMon_1_2_1.R> <production_helpers.R> <out_dir> <scan>
#   <treels|port>

suppressMessages({
  library(dplyr); library(data.table); library(rlas); library(lidR); library(nabor); library(terra); library(e1071)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[4]; scan <- args[5]; mode <- args[6]
stopifnot(mode %in% c("treels", "port"))
suppressMessages(if (mode == "treels") library(TreeLS) else library(IntELiMon))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(args[3])
load_production(args[2], c("las2xyz", "nnFilter2", "nnFilter3", "toMetrics", "pointsByZSlice", "ladVoxels", "lad.profile", "lai",
                           "FHiD"))

timing <- list()
timed <- function(label, expr) {
  t0 <- Sys.time(); value <- force(expr)
  timing[[label]] <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  value
}
bMax <- 30

# The six TreeLS calls production makes, and their ports
if (mode == "treels") {
  vsample <- function(las, s) tlsSample(las, smp.voxelize(s))
  metrics <- function(las, which) fastPointMetrics(las, ptm.knn(25), fastPointMetrics.available()[which])
  tmap <- function(las) treeMap(las, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0)
  tpoints <- function(las, map) treePoints(las, map, trp.crop())
  spoints <- function(las) stemPoints(las, stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1))
  inventory <- function(las) as.data.table(tlsInventory(las, d_method = shapeFit(shape = "circle", algorithm = "ransac")))
} else {
  vsample <- tls_voxel_sample
  metrics <- function(las, which) tls_point_metrics(las, 25, which)
  tmap <- function(las) tls_tree_map(las, min_h = 2, max_h = 4, min_votes = 1)
  tpoints <- tls_tree_points
  spoints <- function(las) tls_stem_points(las, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  inventory <- tls_inventory
}

las <- timed("read", readLAS(args[1]))
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
rm(las)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
thin <- timed("thin 2 cm", vsample(las_norm, 0.02))
chm <- rasterize_canopy(thin, res = .5, p2r(0.7))
chmScanarea <- 3600 - sum(is.na(values(chm)))

set.seed(1)
Stems <- timed("stem metrics", metrics(thin, c(16, 11)))
tlsfilter <- filter_poi(Stems, Verticality > 80, Verticality < 95)
tlsfilter <- filter_poi(tlsfilter, Eigentropy < .03)
map <- timed("tree map", tmap(tlsfilter))
rm(Stems, tlsfilter)
if (object.size(map) > 20000L) {
  las_norm <- timed("tree points", tpoints(las_norm, map))
  las_norm <- timed("stem points", spoints(las_norm))
  inv <- timed("inventory", inventory(las_norm))[, .(TreeID, X, Y, Radius, Error, H)]
} else {
  las_norm@data$Stem <- FALSE
  inv <- data.table(TreeID = integer(), X = numeric(), Y = numeric(), Radius = numeric(), Error = numeric(), H = numeric())
}
inv[, DBH := Radius * 39.37 * 2]
inv[, BasalA := DBH^2 * 0.005454]

lad <- if (max(thin$Z) > 2L) lad.profile(ladVoxels(thin)) else NULL
ground <- filter_poi(lasCls, Classification == 2L)
nonocarea <- 900 - sum(values(rasterize_density(vsample(ground, 1), res = 1)) == 0)
rm(lasCls, ground, thin); invisible(gc())

n_trees <- nrow(inv)
out <- data.table(scan = scan, mode = mode, TreesN = n_trees, TBA = sum(inv$BasalA),
                  Basalarea = sum(inv$BasalA) / (0.000247105 * nonocarea),
                  MDBH = if (n_trees) mean(inv$DBH) else 0, MeanTH = if (n_trees) mean(inv$H) else 0,
                  MaxTH = if (n_trees) max(inv$H) else 0,
                  SDHT = if (n_trees > 1) sd(inv$H) else 0, nonocarea = nonocarea, LAI = if (is.null(lad)) 0 else lai(lad),
                  FHD = if (is.null(lad)) 0 else FHiD(lad), stem_points = sum(las_norm$Stem))

las_norm@data[Stem == TRUE, Classification := 20L]
justfuels <- filter_poi(las_norm, Classification < 18)
rm(las_norm); invisible(gc())
mVolvox <- vsample(justfuels, 0.02)
thin2 <- vsample(justfuels, 0.1)
cnt <- function(l, lo, hi) sum(l$Z > lo & l$Z <= hi)
out[, `:=`(mGCvol = cnt(mVolvox, 0, 1) / nonocarea, mUSvol = cnt(mVolvox, 1, 3) / nonocarea,
           mMSvol = cnt(mVolvox, 3, 9) / nonocarea,
           mOSvol = cnt(mVolvox, 9, bMax) / nonocarea, GCvol = cnt(thin2, 0, 1) / 1000 / nonocarea,
           USvol = cnt(thin2, 1, 3) / 1000 / nonocarea,
           MSvol = cnt(thin2, 3, 9) / 1000 / nonocarea, OSvol = cnt(thin2, 9, bMax) / 1000 / nonocarea)]
CBH <- as.numeric(quantile(thin2$Z[thin2$Z > 1], 0.25))
chm[chm < CBH] <- 0; chm[chm > CBH] <- 1
out[, `:=`(CBH = CBH, canopyCover = sum(values(chm), na.rm = TRUE) / chmScanarea)]
rm(mVolvox, thin2); invisible(gc())

veght0to3m <- filter_poi(justfuels, Z > 0L, Z < 3L)
out <- cbind(out, toMetrics(veght0to3m, "fuel0_3"))
veght0to3m <- timed("fuel metrics", metrics(veght0to3m, c(6, 7, 17, 16, 22)))
veght0to3m <- filter_poi(veght0to3m, Verticality < 80)
veght0to3m <- filter_poi(veght0to3m, ZRange < 0.3)
vegrast <- grid_canopy(veght0to3m, res = .5, p2r(0.2))
vegrast <- raster::focal(vegrast, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
veght2 <- tryCatch({
  ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c("circular")))
  v <- segment_trees(veght0to3m, silva2016(vegrast, ttops))
  v@data[treeID < 200, Classification := 21L]
  v
}, error = function(e) { cat("no shrubs:", conditionMessage(e), "\n"); veght0to3m })
shrubs <- filter_poi(veght2, Z > 0L, Classification == 21L)
fuelht <- filter_poi(veght2, Z > 0L, Classification < 21L, Z < 3L)
CWD <- filter_poi(fuelht, Linearity < 0.5, Planarity > 0.47, EigenRatio2d < 0.4, Verticality < 68)
CWD <- tryCatch(nnFilter3(CWD), error = function(e) filter_poi(CWD, FALSE))
out <- cbind(out, toMetrics(shrubs, "shrubs_"), toMetrics(fuelht, "fine_"), toMetrics(filter_poi(fuelht, Linearity > 0.8),
                                                                                      "hr0_10_"),
             toMetrics(CWD, "hr100_1000_"))
for (k in names(timing)) set(out, j = paste0("secs_", gsub(" ", "_", k)), value = round(timing[[k]], 2))

out <- as.data.table(lapply(out, function(v) if (is.numeric(v)) fifelse(is.finite(v), v, 0) else v))
fwrite(out, file.path(out_dir, paste0(scan, "_", mode, "_metrics.csv")))
fwrite(inv, file.path(out_dir, paste0(scan, "_", mode, "_inv.csv")))
cat(sprintf("%s %s: %d trees, BA %.1f, CBH %.2f, stem points %d\n", scan, mode, n_trees, out$Basalarea, CBH, out$stem_points))
