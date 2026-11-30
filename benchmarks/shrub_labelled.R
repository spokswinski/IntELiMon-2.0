# Scores the pipeline's lidR shrub search and the grid prototype (benchmarks/shrub_grid.R) against hand labels, on plots of
# the SegmentedForests dataset (Zenodo 17396681), whose Class 0 is shrub and 1 is ground and ground vegetation.
#
# The labels are used only for scoring. Each 15 m circle is prepared with the pipeline's own steps: CSF ground, terrain
# model, noise filter, height normalisation and TreeLS stem removal. Differences from a pipeline run: the clouds are not
# single scans (so there is no beam tracing), they are thinned to one point per voxel, and arbor is not run.
#
# Scored on 25 cm cells. A cell is a labelled shrub cell if it holds 3 or more distinct 2 cm voxels of Class 0 points at the
# minimum height or higher. "grid" is the prototype with its shrub rule: a connected filled layer starting at the minimum
# height or higher. "any_vegetation" is a baseline: every cell with 3 or more such voxels of any non-stem point.
#
# Usage: Rscript benchmarks/shrub_labelled.R <folder with plot_NN.laz> <result dir> <thinning voxel, m> [plot numbers]
suppressMessages({
  library(data.table)
  library(lidR)
  library(sf)
  library(IntELiMon)
})
source("benchmarks/shrub_grid.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
in_dir <- args[1]
res_dir <- args[2]
thin_m <- as.numeric(args[3])
plots <- if (length(args) > 3) as.integer(args[-(1:3)]) else c(12L, 13L, 14L)
dir.create(file.path(res_dir, "cells"), recursive = TRUE, showWarnings = FALSE)
threads <- parallel::detectCores()
radius <- 15
heights <- c(0.2, 0.3, 0.5)
res <- shrub_grid_params$res

# the cells holding 3 or more distinct 2 cm voxels of these points
held <- function(d) {
  u <- unique(d[, .(cx = as.integer(floor(X / res)), cy = as.integer(floor(Y / res)), vx = floor(X / 0.02),
    vy = floor(Y / 0.02), vz = floor(Z / 0.02))])[, .N, .(cx, cy)]
  u[N >= shrub_grid_params$min_voxels, .(cx, cy)]
}

# the pipeline's preparation, from the clipped cloud to the non-stem points and the stem inventory
prepare <- function(las) {
  set.seed(1)
  ground_cls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
  dtm <- rasterize_terrain(ground_cls, res = .25, pkg = "terra")
  ground_cls <- nn_filter(ground_cls, d = 0.05, n = 2, adaptive = FALSE, threads = threads)
  norm <- normalize_height(ground_cls, dtm, na.rm = TRUE, Wdegenerated = FALSE)
  norm <- filter_poi(norm, Z >= 0L)
  thin <- tls_voxel_sample(norm, 0.02)
  stems <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"), threads)
  stems <- filter_poi(stems, Verticality > 80, Verticality < 95)
  stems <- filter_poi(stems, Eigentropy < .03)
  map <- tls_tree_map(stems, min_h = 2, max_h = 4, min_votes = 1)
  inv <- NULL
  if (object.size(map) > 20000L) {
    norm <- tls_tree_points(norm, map, threads = threads)
    norm <- tls_stem_points(norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1, threads = threads)
    inv <- tls_inventory(norm, span_rule = TRUE, min_points = 10L, merged_stems = TRUE)
    norm@data[Stem == TRUE, Classification := 20L]
  }
  list(fuels = filter_poi(norm, Classification < 18), all = norm@data[, .(X, Y, Z, label)], inv = inv)
}

# the pipeline's shrub search, as in scripts/IntELiMon_2_0_0.R
current_search <- function(fuels) {
  veg <- filter_poi(fuels, Z > 0L, Z < 3L)
  veg <- tls_point_metrics(veg, 25, c("Linearity", "Planarity", "ZRange", "Verticality", "EigenRatio2d"), threads)
  veg <- filter_poi(veg, Verticality < 80)
  veg <- filter_poi(veg, ZRange < 0.3)
  vegrast <- grid_canopy(veg, res = .5, p2r(0.2))
  vegrast <- raster::focal(vegrast, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
  ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c("circular")))
  if (nrow(ttops) == 0) return(list(points = veg@data[0], tops = 0L))
  seg <- segment_trees(veg, silva2016(vegrast, ttops))
  seg@data[treeID < 200, Classification := 21L]
  list(points = seg@data[Classification == 21 & Z > 0], tops = nrow(ttops))
}

scores <- list()
points <- list()
false_by <- list()
for (n in plots) {
  full <- readLAS(file.path(in_dir, sprintf("plot_%02d.laz", n)), select = "xyz0")
  d <- full@data[, .(X, Y, Z, label = as.integer(Class))]
  rm(full)
  # four circles side by side about the middle of the plot
  mid <- c(mean(range(d$X)), mean(range(d$Y)))
  for (q in 1:4) {
    id <- sprintf("plot%02d_%d", n, q)
    cc <- mid + radius * c(c(-1, 1, -1, 1)[q], c(-1, -1, 1, 1)[q])
    p <- d[(X - cc[1])^2 + (Y - cc[2])^2 <= radius^2]
    p[, `:=`(X = X - cc[1], Y = Y - cc[2])]
    p <- unique(p[, .(X, Y, Z, label, vx = floor(X / thin_m), vy = floor(Y / thin_m), vz = floor(Z / thin_m))],
      by = c("vx", "vy", "vz"))[, .(X = round(X, 3), Y = round(Y, 3), Z = round(Z, 3), label)]
    raw_points <- nrow(p)
    las <- LAS(data.frame(X = p$X, Y = p$Y, Z = p$Z, Classification = 0L))
    las@data[, label := p$label]
    rm(p)
    s <- prepare(las)
    rm(las)
    cur <- current_search(s$fuels)
    under <- s$fuels@data[Z > 0 & Z < 3, .(X, Y, Z, label, invStem = FALSE)]
    trees <- if (is.null(s$inv)) NULL else as.data.table(s$inv)[Radius >= 0.05, .(X, Y, Radius)]
    all_in <- s$all[X^2 + Y^2 <= radius^2 & Z > 0 & Z < 3]

    for (h in heights) {
      prm <- modifyList(shrub_grid_params, list(min_height = h))
      g <- shrub_grid(under, trees, prm)$cells
      cells <- g[, .(cx, cy, x, y, grid = shrub, grid_height = height)]
      mark <- function(col, which_cells) {
        cells[, (col) := FALSE]
        cells[which_cells, on = .(cx, cy), (col) := TRUE]
      }
      mark("truth", held(all_in[label == 0L & Z >= h]))
      mark("current", held(cur$points[Z >= h & X^2 + Y^2 <= radius^2]))
      mark("any_vegetation", held(under[Z >= h]))
      for (m in c("current", "grid", "any_vegetation")) {
        scores[[paste(id, h, m)]] <- data.table(circle = id, plot = n, min_height = h, method = m,
          truth_cells = sum(cells$truth), method_cells = sum(cells[[m]]), both = sum(cells$truth & cells[[m]]),
          cells = nrow(cells))
      }
      if (h == 0.3) {
        saveRDS(list(cells = cells, under = under, current = cur$points[, .(X, Y, Z, label)], inv = trees),
          file.path(res_dir, "cells", paste0(id, ".rds")), compress = FALSE)
        # what stands at min_height or more in the cells each method marks that the labels do not: the commonest label there
        high <- all_in[Z >= h, .(n = .N), .(cx = as.integer(floor(X / res)), cy = as.integer(floor(Y / res)), label)]
        top_label <- high[order(-n), .SD[1], .(cx, cy)]
        for (m in c("current", "grid", "any_vegetation")) {
          wrong <- cells[truth == FALSE & get(m) == TRUE, .(cx, cy)]
          wrong[top_label, on = .(cx, cy), label := i.label]
          false_by[[paste(id, m)]] <- wrong[, .(cells = .N), .(label)][, `:=`(plot = n, method = m)]
        }
        # point by point, among all points from min_height to 3 m
        u <- copy(under)[, `:=`(cx = as.integer(floor(X / res)), cy = as.integer(floor(Y / res)))]
        u[cells, on = .(cx, cy), `:=`(shrub = i.grid, height = i.grid_height)]
        picked <- list(current = cur$points[Z >= h & Z < 3 & X^2 + Y^2 <= radius^2, .(label)],
          grid = u[shrub == TRUE & Z >= h & Z <= height & X^2 + Y^2 <= radius^2, .(label)],
          any_vegetation = u[Z >= h & X^2 + Y^2 <= radius^2, .(label)])
        for (m in names(picked)) {
          points[[paste(id, m)]] <- data.table(circle = id, plot = n, method = m, shrub_points = all_in[Z >= h, sum(label == 0L)],
            picked = nrow(picked[[m]]), picked_shrub = sum(picked[[m]]$label == 0L))
        }
      }
    }
    cat(sprintf("%s: %d points after thinning, %d stems, %d shrub seeds\n", id, raw_points,
      if (is.null(s$inv)) 0L else nrow(s$inv), cur$tops))
    rm(s, cur, under, all_in)
    invisible(gc())
  }
  rm(d)
  invisible(gc())
}

scores <- rbindlist(scores)
points <- rbindlist(points)
false_by <- rbindlist(false_by, use.names = TRUE)
tag <- sprintf("thin%gcm", thin_m * 100)
fwrite(scores, file.path(res_dir, paste0("labelled_cells_", tag, ".csv")))
fwrite(points, file.path(res_dir, paste0("labelled_points_", tag, ".csv")))
fwrite(false_by, file.path(res_dir, paste0("labelled_false_", tag, ".csv")))

summarise <- function(x) {
  x[, .(found_pct = round(100 * sum(both) / sum(truth_cells), 1), correct_pct = round(100 * sum(both) / sum(method_cells), 1),
    f1 = round(2 * sum(both) / (sum(truth_cells) + sum(method_cells)), 2),
    method_cover_pct = round(100 * sum(method_cells) / sum(cells), 1),
    label_cover_pct = round(100 * sum(truth_cells) / sum(cells), 1))]
}
options(width = 200)
cat("\ncells, all plots pooled\n")
print(scores[, summarise(.SD), keyby = .(min_height, method)])
cat("\ncells by plot, minimum height 0.3 m\n")
print(scores[min_height == 0.3, summarise(.SD), keyby = .(plot, method)])
cat("\npoints from 0.3 to 3 m\n")
print(points[, .(shrub_points_found_pct = round(100 * sum(picked_shrub) / sum(shrub_points), 1),
  picked_that_are_shrub_pct = round(100 * sum(picked_shrub) / sum(picked), 1)), keyby = .(plot, method)])
cat("\ncells marked by a method but not by the labels, by the commonest label at 0.3 m or more (NA: no points that high)\n")
print(dcast(false_by[, .(cells = sum(cells)), .(method, label)], label ~ method, value.var = "cells", fill = 0))
