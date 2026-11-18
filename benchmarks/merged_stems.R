# Looks for stems that the ported TreeLS steps merge into one tree: per tree, the 2 cm connected groups of the breast-height slice
# points (tls_inventory's slice, 1.05-1.55 m), how the points split between them, and the circle fit of all points against the fit
# of the largest group alone. A tree map position between two stems gives two groups with a similar number of points, and a fit
# around both that is much wider than either.
#
# Usage: Rscript benchmarks/merged_stems.R <input.las> <IntELiMon_1_2_1.R> <production_helpers.R> <out_csv>

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
source(args[3])
load_production(args[2], c("las2xyz", "nnFilter2"))
cell <- 0.02
slice_lo <- 1.05
slice_hi <- 1.55

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las, lasCls)
thin <- tls_voxel_sample(las_norm, 0.02)
seeds <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))
seeds <- filter_poi(seeds, Verticality > 80, Verticality < 95, Eigentropy < .03)
map <- tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1)
tp <- tls_stem_points(tls_tree_points(las_norm, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
set.seed(1)
inv <- tls_inventory(tp)
slice <- tp@data[Stem == TRUE & Z > slice_lo & Z < slice_hi & TreeID > 0, .(TreeID, X, Y, Z)]

fit_diameter <- function(d) {
  if (nrow(d) < 3) return(NA_real_)
  l <- suppressMessages(lidR::LAS(data.table(X = d$X, Y = d$Y, Z = d$Z)))
  f <- IntELiMon:::tls_circle_fit(IntELiMon:::tls_xyz(l), "ransac", 10, 0.9, 0.95, 10)
  if (is.null(f)) NA_real_ else f$Radius * 200
}
rows <- lapply(split(slice, slice$TreeID), function(d) {
  g <- IntELiMon:::.tls_cluster_groups(d$X, d$Y, cell)
  n <- as.numeric(table(factor(g, levels = seq_len(max(g)))))
  data.table(TreeID = d$TreeID[1], n_slice = nrow(d), n_groups = length(n), n_groups_10 = sum(n >= 10),
             frac_largest = n[1] / nrow(d), frac_second = if (length(n) > 1) n[2] / nrow(d) else 0,
             dbh_largest = fit_diameter(d[g == 1L]))
})
res <- rbindlist(rows)
res <- inv[, .(TreeID, X, Y, dbh_all = Radius * 200, H)][res, on = "TreeID"]
res[, range_m := sqrt(X^2 + Y^2)]
fwrite(res, args[4])
cat(sprintf("%s: %d trees; fits over 60 cm: %d; with a second group of at least 10 points: %d\n", basename(args[1]), nrow(res),
            sum(res$dbh_all > 60, na.rm = TRUE), sum(res$n_groups_10 > 1)))
