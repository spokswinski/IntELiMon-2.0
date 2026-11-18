# Which tls_tree_map or seed setting recovers the stems that arbor finds. Seeds and tree maps are rebuilt for one scan with
# several settings, and each map is scored by how many of arbor's trees of 4 m or more (with wood at 2-4 m, from
# seed_diagnosis.R's csv) have a map position within 0.5 m, and how many positions the map has in all.
# Settings: seed window (verticality, eigentropy), then min_density, max_d, pixel_size and h_step of tls_tree_map.
#
# Usage: Rscript benchmarks/seed_map_sweep.R <input.las> <diagnosis.csv> <IntELiMon_1_2_1.R> <production_helpers.R> <out_csv>

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
source(args[4])
load_production(args[3], c("las2xyz", "nnFilter2"))
trees <- fread(args[2])

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las, lasCls)
thin <- tls_voxel_sample(las_norm, 0.02)
m <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))

score <- function(name, seeds, ...) {
  t0 <- Sys.time()
  map <- tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1, ...)
  pos <- tls_map_positions(map)
  near_map <- function(x, y) any(sqrt((pos$X - x)^2 + (pos$Y - y)^2) < 0.5)
  found <- if (nrow(pos)) mapply(near_map, trees$x, trees$y) else FALSE
  data.table(setting = name, seeds = npoints(seeds), map_positions = nrow(pos), arbor_trees = nrow(trees),
             arbor_in_map = sum(found),
             secs = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
}
std <- filter_poi(m, Verticality > 80, Verticality < 95, Eigentropy < .03)
wide <- filter_poi(m, Verticality > 70, Verticality < 100, Eigentropy < .03)
loose <- filter_poi(m, Verticality > 70, Verticality < 100, Eigentropy < .05)
res <- rbindlist(list(
  score("standard (2.0 pipeline)", std),
  score("min_density 0.05", std, min_density = 0.05),
  score("min_density 0.02", std, min_density = 0.02),
  score("min_density 0.01", std, min_density = 0.01),
  score("max_d 0.3", std, max_d = 0.3),
  score("max_d 0.8", std, max_d = 0.8),
  score("pixel_size 0.05", std, pixel_size = 0.05),
  score("h_step 0.25", std, h_step = 0.25),
  score("wide verticality 70-100", wide),
  score("wide verticality 70-100, eigentropy 0.05", loose),
  score("wide verticality, min_density 0.02", wide, min_density = 0.02),
  score("wide verticality, min_density 0.02, max_d 0.3", wide, min_density = 0.02, max_d = 0.3)
))
fwrite(res, args[5])
print(res)
