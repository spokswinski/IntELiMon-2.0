# Writes one classified LAS per scan for visual checking of the three stem finders: the normalized point cloud with stem points
# classified 20 and three new fields holding each method's tree identifier (0 where the method found no stem):
#   treels_id  IntELiMon 2.0 with the ported TreeLS steps (tree map, tree points, stem points)
#   arbor_id   arbor's wood points of the trees arbor reported (arbor's own tree identifier)
#   hybrid_id  arbor's stem positions with the ported TreeLS stem points; the identifier is arbor's tree identifier
# Only trees that reach the inventory (the trees in that method's tree list) are labelled. The TreeLS inventories leave out trees
# with fewer than 10 slice points, whose circle fit is not a measurement. Ground stays class 2.
# arbor_export.R and arbor_trees_csv.R must have run on the same scan first, so the run folder holds arbor.rds and
# arbor_stock.csv.
#
# With a sixth argument (a min_density for tls_tree_map, e.g. 0.02) a fourth field, treels_dens_id, holds the TreeLS-only result
# with that tree map setting (the 2.0 default is 0.1). seed_diagnosis.R and seed_map_sweep.R show why a lower value recovers
# stems in dense scenes.
#
# Usage: Rscript benchmarks/stem_las.R <input.las> <run_dir> <IntELiMon_1_2_1.R> <production_helpers.R> <output.las> [min_density]

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
run_dir <- args[2]
source(args[4])
load_production(args[3], c("las2xyz", "nnFilter2"))
t0 <- Sys.time()

slice_lo <- 1.05 # tlsInventory defaults: dh = 1.3, dw = 0.5
slice_hi <- 1.55
label_tol <- 0.05
min_slice_points <- 10L # shapeFit samples 10 points per RANSAC draw
arb <- readRDS(file.path(run_dir, "arbor.rds"))
arbor_trees <- fread(file.path(run_dir, "arbor_stock.csv"))

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)

# arbor labels go on the full-resolution points before normalization: PointSourceID holds the tree, UserData the wood flag
pts <- arb$points
nearest <- knn(as.matrix(pts[, .(X, Y, Z)]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1)
hit <- as.vector(nearest$nn.idx)
close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
rm(nearest, hit, close, pts)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las, lasCls)
invisible(gc())
n <- npoints(las_norm)
label <- as.integer(las_norm@data$PointSourceID)
wood <- las_norm@data$UserData == 1L

# TreeLS only: the steps of the 2.0 pipeline, inventory with seed 1
thin <- tls_voxel_sample(las_norm, 0.02)
seeds <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))
seeds <- filter_poi(seeds, Verticality > 80, Verticality < 95, Eigentropy < .03)
treels_ids <- function(map) {
  id <- integer(n)
  if (nrow(tls_map_positions(map)) > 0) {
    tp <- tls_stem_points(tls_tree_points(las_norm, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
    set.seed(1)
    inv <- tls_inventory(tp, min_points = 10L)
    id <- fifelse(tp@data$Stem & tp@data$TreeID %in% inv$TreeID, as.integer(tp@data$TreeID), 0L)
  }
  id
}
treels_id <- treels_ids(tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1))
dens_map <- if (length(args) > 5) tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1, min_density = as.numeric(args[6]))
treels_dens_id <- if (is.null(dens_map)) NULL else treels_ids(dens_map)
rm(thin, seeds)

# arbor: wood points of the trees in its inventory
arbor_id <- fifelse(wood & label %in% arbor_trees$treeID, label, 0L)

# hybrid: arbor positions as the tree map, then the ported stem points and inventory with the span rule
d <- data.table(X = las_norm@data$X, Y = las_norm@data$Y, Z = las_norm@data$Z, TreeID = label, wood = as.integer(wood))
d <- d[TreeID > 0]
heights <- d[, .(H = max(Z)), by = TreeID]
wood_slice <- d[wood == 1L & Z > slice_lo & Z < slice_hi, .(X = median(X), Y = median(Y), n = .N), by = TreeID]
keep <- wood_slice[heights, on = "TreeID", nomatch = NULL][H >= 2 & n >= min_slice_points]
rm(d)
hybrid_id <- integer(n)
if (nrow(keep)) {
  tp <- tls_stem_points(tls_tree_points(las_norm, keep[, .(TreeID, X, Y)]), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  set.seed(1)
  inv <- tls_inventory(tp, span_rule = TRUE)
  hybrid_id <- fifelse(tp@data$Stem & tp@data$TreeID %in% inv$TreeID, as.integer(tp@data$TreeID), 0L)
  rm(tp, inv)
}

las_norm@data$PointSourceID <- 0L
las_norm@data$UserData <- 0L
las_norm <- add_lasattribute(las_norm, treels_id, "treels_id", "IntELiMon 2.0 TreeLS stem tree id")
las_norm <- add_lasattribute(las_norm, arbor_id, "arbor_id", "arbor tree id of wood points")
las_norm <- add_lasattribute(las_norm, hybrid_id, "hybrid_id", "arbor map + TreeLS fit tree id")
if (!is.null(treels_dens_id)) {
  las_norm <- add_lasattribute(las_norm, treels_dens_id, "treels_dens_id", "TreeLS tree id, lower min_density")
}
any_dens <- if (is.null(treels_dens_id)) FALSE else treels_dens_id > 0L
stem <- (treels_id > 0L | arbor_id > 0L | hybrid_id > 0L | any_dens) & las_norm@data$Classification != 2L
las_norm@data$Classification <- fifelse(stem, 20L, las_norm@data$Classification)
writeLAS(las_norm, args[5])
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
if (!is.null(treels_dens_id)) cat(sprintf("treels_dens_id: %d stem points, %d trees
", sum(treels_dens_id > 0), uniqueN(treels_dens_id[treels_dens_id > 0])))
cat(sprintf("%s: %d points; stem points treels %d (%d trees), arbor %d (%d), hybrid %d (%d); %.0f s\n", basename(args[5]), n,
            sum(treels_id > 0), uniqueN(treels_id[treels_id > 0]), sum(arbor_id > 0), uniqueN(arbor_id[arbor_id > 0]),
            sum(hybrid_id > 0), uniqueN(hybrid_id[hybrid_id > 0]), secs))
