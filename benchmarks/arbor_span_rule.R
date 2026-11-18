# Arbor's own stems with the span rule applied to their diameters, on one field-matched scan.
# Each tree in arbor_stock.csv keeps arbor's position and its diameter, except where the span rule fires. The rule is judged on a
# circle fitted (RANSAC, as in tls_inventory) to arbor's wood points of that tree in the 1.05-1.55 m slice: where the points cover
# less than 120 degrees of the circle and the diameter moves more than 10 cm across 5 fits, the diameter becomes 1.2 times the
# visible stem width. Trees with fewer than 10 wood points in the slice keep arbor's diameter.
# arbor_export.R and arbor_trees_csv.R must have run on the same scan first. Writes arbor_rule.csv in the run folder, with the
# columns of arbor_stock.csv plus the rule's diagnostics, so arbor_field_score.py scores it like the other arbor variants.
#
# Usage: Rscript benchmarks/arbor_span_rule.R <input.las> <run_dir> <IntELiMon_1_2_1.R> <production_helpers.R>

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
trees <- fread(file.path(run_dir, "arbor_stock.csv"))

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
d <- las_norm@data
in_slice <- d$UserData == 1L & d$Z > slice_lo & d$Z < slice_hi & d$PointSourceID %in% trees$treeID
slice <- data.table(TreeID = as.integer(d$PointSourceID), X = d$X, Y = d$Y, Z = d$Z)[in_slice]
rm(d, las_norm)
slice <- slice[, if (.N >= min_slice_points) .SD, by = TreeID]

# The same RANSAC circle fit as tls_inventory (a 1 mm grid, 10 points per draw)
fit <- function(X, Y, Z) {
  if (length(X) < 3) return(NULL)
  l <- suppressMessages(lidR::LAS(data.table(X, Y, Z)))
  IntELiMon:::tls_circle_fit(IntELiMon:::tls_xyz(l), "ransac", 10, 0.9, 0.95, 10)
}
set.seed(1)
fits <- slice[, fit(X, Y, Z), by = TreeID]
out <- fits[order(TreeID)]
out$H <- 0
out$h_radius <- 1.3
out <- as.data.frame(IntELiMon:::tls_span_rule(out, slice, fit, 120, 10, 5, 1.2, 0.02))
res <- merge(trees, out[, c("TreeID", "Radius", "Arc", "Spread", "Span", "SpanRule")], by.x = "treeID", by.y = "TreeID",
             all.x = TRUE)
res$rule <- !is.na(res$SpanRule) & res$SpanRule
res$dbh_arbor <- res$dbh
res$dbh <- ifelse(res$rule, 2 * res$Radius, res$dbh) # metres, as in arbor_stock.csv
fwrite(res, file.path(run_dir, "arbor_rule.csv"))
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("%s: %d arbor trees, %d with a fit, rule changed %d diameters; %.0f s\n", basename(run_dir), nrow(res),
            sum(!is.na(res$Arc)), sum(res$rule), secs))
