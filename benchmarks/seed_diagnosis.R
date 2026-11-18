# Why the ported tls_tree_map misses stems that arbor finds. For each arbor tree of at least 4 m with wood points at 2-4 m
# (the band the tree map searches), this asks which seed criterion removes its points: the seeds are 2 cm voxel points whose
# 25-neighbour Verticality is between 80 and 95 and whose Eigentropy is under 0.03, then
# tls_tree_map(min_h = 2, max_h = 4, min_votes = 1) votes on them. It also reports what the tree map keeps.
# arbor_export.R must have run on the same scan.
#
# Writes <out_csv> (one row per arbor tree) and prints a summary.
# Usage: Rscript benchmarks/seed_diagnosis.R <input.las> <arbor.rds> <IntELiMon_1_2_1.R> <production_helpers.R> <out_csv>

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
source(args[4])
load_production(args[3], c("las2xyz", "nnFilter2"))
label_tol <- 0.05
arb <- readRDS(args[2])

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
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

thin <- tls_voxel_sample(las_norm, 0.02)
m <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))
d <- m@data
near <- knn(as.matrix(las_norm@data[, .(X, Y, Z)]), as.matrix(d[, .(X, Y, Z)]), k = 1)$nn.idx[, 1]
d[, `:=`(tree = as.integer(las_norm@data$PointSourceID[near]), wood = las_norm@data$UserData[near] == 1L)]
d[, `:=`(vert_ok = Verticality > 80 & Verticality < 95, eig_ok = Eigentropy < .03)]
band <- d[Z >= 2 & Z <= 4]

seeds <- filter_poi(m, Verticality > 80, Verticality < 95, Eigentropy < .03)
map <- tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1)
pos <- tls_map_positions(map)

heights <- las_norm@data[PointSourceID > 0, .(H = max(Z)), by = .(tree = as.integer(PointSourceID))]
per_tree <- band[wood & tree > 0, .(n_band = .N, vert_ok = mean(vert_ok), eig_ok = mean(eig_ok),
                                    both = mean(vert_ok & eig_ok), vert_med = median(Verticality),
                                    eig_med = median(Eigentropy), x = median(X), y = median(Y)), by = tree]
per_tree <- heights[per_tree, on = "tree"][H >= 4]
near_map <- function(x, y) any(sqrt((pos$X - x)^2 + (pos$Y - y)^2) < 0.5)
per_tree[, in_map := if (nrow(pos)) mapply(near_map, x, y) else FALSE]
fwrite(per_tree, args[5])

cat(sprintf("%s: arbor trees of 4 m or more with wood at 2-4 m: %d; tree map positions: %d; of those, in the map: %d\n",
            basename(args[1]), nrow(per_tree), nrow(pos), sum(per_tree$in_map)))
cat(sprintf("  wood points at 2-4 m that pass: verticality %.2f, eigentropy %.2f, both %.2f (all arbor trees pooled)\n",
            band[wood & tree > 0, mean(vert_ok)], band[wood & tree > 0, mean(eig_ok)],
            band[wood & tree > 0, mean(vert_ok & eig_ok)]))
cat(sprintf("  median verticality %.1f, median eigentropy %.3f; seeds kept in the band: %d of %d points\n",
            band[wood & tree > 0, median(Verticality)], band[wood & tree > 0, median(Eigentropy)],
            band[, sum(vert_ok & eig_ok)], nrow(band)))
cat(sprintf("  trees with at least 5 seeds in the band: %d\n", sum(per_tree$n_band * per_tree$both >= 5)))
