# Runs production 1.2.1's fuel steps with three sources of stems and shrubs, on the production locked packages:
#   production      production stems, removed as today, then production's shrub search
#   arbor_trees     stems from arbor instances classed as trees, then production's shrub search
#   arbor_classes   the same stems, with shrubs and saplings taken from arbor's classes instead of the shrub search
# Saplings stay in the fuel volumes and leave the shrub and fine fuel layers. Exploratory only.
#
# Usage: Rscript benchmarks/arbor_fuels.R <input.ptx> <arbor.rds> <classes.csv or none> <IntELiMon_1_2_1.R> <out.csv>
#   <production_helpers.R>

suppressMessages({
  library(dplyr); library(data.table); library(rlas); library(lidR); library(TreeLS); library(nabor); library(terra)
  library(e1071); library(sf)
})
args <- commandArgs(trailingOnly = TRUE)
scan <- sub("\\.ptx$", "", basename(args[1]))
plot_id <- as.integer(strsplit(scan, "_")[[1]][2])

source(args[6])
load_production(args[4], c("toMetrics", "las2xyz", "nnFilter2", "nnFilter3"))

radius <- 15
bMax <- 30
label_tol <- 0.05
in_per_m <- 39.37
ft2_per_in2 <- 0.005454
timed <- function(label, expr) {
  t0 <- Sys.time(); value <- force(expr)
  cat(sprintf("  %-22s %7.1f s\n", label, as.numeric(difftime(Sys.time(), t0, units = "secs")))); value
}

tmp <- tempfile(fileext = ".las")
production_las(args[4], args[1], tmp, radius)
las <- readLAS(tmp)
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
ground <- filter_poi(lasCls, Classification == 2L)
dens <- terra::values(rasterize_density(tlsSample(ground, smp.voxelize(1)), res = 1))
nonocarea <- 900 - sum(dens == 0)
rm(las, ground)

pts <- readRDS(args[2])$points
nearest <- timed("label from arbor", knn(as.matrix(pts[, c("X", "Y", "Z")]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1))
hit <- as.vector(nearest$nn.idx)
close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
rm(nearest, hit, close, pts)
las_norm <- tlsNormalize2(lasCls, dtm, min_res = 0.5, keep_ground = TRUE)
las_norm <- filter_poi(las_norm, Z >= 0L)
rm(lasCls); invisible(gc())
thin_all <- tlsSample(las_norm, smp.voxelize(0.02))

hough <- function() stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
zero_shrub <- function() {
  data.table(ShrubsN = 0, shrubArea = 0, scaledShrubArea = 0, MeanSH = 0, MeanSA = 0, MaxSH = 0, SDSHT = 0, MeanSD = 0, MaxSD = 0,
             MinSD = 0, SDSD = 0)
}

# Same steps as production from its stem removal onward. Stem must already be set. classes holds arbor's classes, or is NULL
# to use production's shrub search.
fuel_steps <- function(cloud, inv, classes = NULL) {
  set.seed(1)
  cloud@data[Stem == TRUE, Classification := 20L]
  justfuels <- filter_poi(cloud, Classification < 18)
  m_vox <- tlsSample(justfuels, smp.voxelize(0.02))
  count_bin <- function(v, lo, hi) sum(v$Z > lo & v$Z <= hi)
  thin2 <- tlsSample(justfuels, smp.voxelize(0.1))
  treefuels <- filter_poi(thin2, Z > 1L)
  CBH <- as.numeric(quantile(treefuels$Z, 0.25))
  chm <- rasterize_canopy(thin_all, res = .5, p2r(0.7))
  scan_area <- 3600 - sum(is.na(terra::values(chm)))
  chm[chm < CBH] <- 0
  chm[chm > CBH] <- 1
  out <- data.table(
    TBA = sum(inv$DBH^2 * ft2_per_in2), TreesN = nrow(inv), MDBH = mean(inv$DBH), MeanTH = mean(inv$H), MaxTH = max(inv$H),
    SDHT = sd(inv$H),
    Basalarea = sum(inv$DBH^2 * ft2_per_in2) / (0.000247105 * nonocarea), nonocarea = nonocarea, CBH = CBH,
    canopyCover = sum(terra::values(chm), na.rm = TRUE) / scan_area,
    mGCvol = count_bin(m_vox, 0, 1) / nonocarea, mUSvol = count_bin(m_vox, 1, 3) / nonocarea,
    mMSvol = count_bin(m_vox, 3, 9) / nonocarea,
    mOSvol = count_bin(m_vox, 9, bMax) / nonocarea, GCvol = count_bin(thin2, 0, 1) / 1000 / nonocarea,
    USvol = count_bin(thin2, 1, 3) / 1000 / nonocarea, MSvol = count_bin(thin2, 3, 9) / 1000 / nonocarea,
    OSvol = count_bin(thin2, 9, bMax) / 1000 / nonocarea
  )
  veg <- filter_poi(justfuels, Z > 0L, Z < 3L)
  out <- cbind(out, toMetrics(veg, "fuel0_3"))
  all_metrics <- fastPointMetrics.available()
  veg <- fastPointMetrics(veg, ptm.knn(25), all_metrics[c(6, 7, 17, 16, 22)])
  veg <- filter_poi(veg, Verticality < 80)
  veg <- filter_poi(veg, ZRange < 0.3)
  if (is.null(classes)) {
    vegrast <- grid_canopy(veg, res = .5, p2r(0.2))
    vegrast <- raster::focal(vegrast, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
    ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c("circular")))
    veg2 <- segment_trees(veg, silva2016(vegrast, ttops))
    veg2@data[treeID < 200, Classification := 21L]
  } else {
    veg2 <- veg
    veg2@data$treeID <- as.integer(veg2$PointSourceID)
    veg2@data[treeID %in% classes[cls == "shrub"]$TreeID, Classification := 21L]
    veg2@data[treeID %in% classes[cls == "sapling"]$TreeID, Classification := 22L]
  }
  shrubs <- filter_poi(veg2, Z > 0L, Classification == 21L)
  out <- cbind(out, toMetrics(shrubs, "shrubs_"))
  sfm <- zero_shrub()
  if (npoints(shrubs) > 100L) {
    list_sh <- crown_metrics(shrubs, func = .stdtreemetrics, geom = "convex")
    dist_sh <- st_distance(list_sh)
    sfm <- data.table(ShrubsN = nrow(list_sh), shrubArea = sum(list_sh$convhull_area),
                      scaledShrubArea = sum(list_sh$convhull_area) / (0.000247105 * nonocarea),
                      MeanSH = mean(list_sh$Z), MeanSA = mean(list_sh$convhull_area), MaxSH = max(list_sh$Z),
                      SDSHT = sd(list_sh$Z),
                      MeanSD = mean(dist_sh), MaxSD = max(dist_sh), MinSD = min(dist_sh), SDSD = sd(dist_sh))
  }
  fuelht <- filter_poi(veg2, Z > 0L, Classification < 21L, Z < 3L)
  out <- cbind(out, sfm, toMetrics(fuelht, "fine_"), toMetrics(filter_poi(fuelht, Linearity > 0.8), "hr0_10_"))
  cwd <- filter_poi(fuelht, Linearity < 0.5)
  cwd <- filter_poi(cwd, Planarity > 0.47)
  cwd <- filter_poi(cwd, EigenRatio2d < 0.4)
  cwd <- filter_poi(cwd, Verticality < 68)
  cwd <- nnFilter3(cwd)
  out <- cbind(out, toMetrics(cwd, "hr100_1000_"))
  if (!is.null(classes)) {
    sap <- filter_poi(veg2, Z > 0L, Classification == 22L)
    out[, `:=`(SaplingsN = sum(classes$cls == "sapling"), sapling_points_0_3 = npoints(sap))]
  }
  for (col in names(out)) if (is.na(out[[col]])) set(out, j = col, value = 0)
  out
}

results <- list()
cat(scan, "production\n")
set.seed(1)
Stems <- fastPointMetrics(thin_all, ptm.knn(25), fastPointMetrics.available()[c(16, 11)])
tlsfilter <- filter_poi(Stems, Verticality > 80, Verticality < 95)
tlsfilter <- filter_poi(tlsfilter, Eigentropy < .03)
map <- treeMap(tlsfilter, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0)
rm(Stems, tlsfilter); invisible(gc())
tp <- stemPoints(treePoints(las_norm, map, trp.crop()), hough())
inv <- as.data.table(tlsInventory(tp, d_method = shapeFit(shape = "circle", algorithm = "ransac")))
inv[, DBH := Radius * in_per_m * 2]
results$production <- timed("fuel steps", fuel_steps(tp, inv))
results$production[, variant := "production"]
rm(tp, map); invisible(gc())

if (args[3] != "none") {
  classes <- fread(args[3])[plot == plot_id]
  cat(scan, "arbor stems\n")
  cloud <- las_norm
  cloud@data$TreeID <- as.integer(cloud$PointSourceID)
  cloud@data$TreeID[!(cloud$TreeID %in% classes[cls == "tree"]$TreeID)] <- 0L
  set.seed(1)
  tp <- stemPoints(cloud, hough())
  inv <- as.data.table(tlsInventory(tp, d_method = shapeFit(shape = "circle", algorithm = "ransac")))
  inv[, DBH := Radius * in_per_m * 2]
  # Pieces merged into a tree count as stem wood but have no DBH of their own
  tp@data[PointSourceID %in% classes[cls == "fragment"]$TreeID & UserData == 1L, Stem := TRUE]
  results$arbor_trees <- timed("fuel steps", fuel_steps(data.table::copy(tp), inv))
  results$arbor_trees[, variant := "arbor_trees"]
  results$arbor_classes <- timed("fuel steps", fuel_steps(tp, inv, classes))
  results$arbor_classes[, variant := "arbor_classes"]
}
out <- rbindlist(results, fill = TRUE)
out[, scan := scan]
fwrite(out, args[5])
cat(scan, "done\n")
