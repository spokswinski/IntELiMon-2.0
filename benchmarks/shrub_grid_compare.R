# Runs the grid shrub prototype (benchmarks/shrub_grid.R) on captured scans and compares it with the pipeline's lidR shrub
# search on the same points. Also reruns the grid with other settings and with half of the points. There is no field shrub
# data for these scans, so this measures how the two differ and how steady the grid is, not which is right.
#
# Usage: Rscript benchmarks/shrub_grid_compare.R <capture run dir> <result dir>
source("benchmarks/shrub_grid.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
run <- args[1]
res_dir <- args[2]
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
map_dir <- file.path(run, "grid")
dir.create(map_dir, showWarnings = FALSE)

variants <- list(
  default = list(), res_0.2 = list(res = 0.2), res_0.5 = list(res = 0.5, min_voxels = 3),
  min_height_0.2 = list(min_height = 0.2), min_height_0.5 = list(min_height = 0.5),
  max_gap_0.2 = list(max_gap = 0.2), max_gap_0.5 = list(max_gap = 0.5),
  min_voxels_1 = list(min_voxels = 1), min_voxels_6 = list(min_voxels = 6), min_seen_3 = list(min_seen = 3),
  min_seen_10 = list(min_seen = 10), radius_10 = list(radius = 10), trunk_buffer_0.2 = list(trunk_buffer = 0.2)
)

compare <- list()
sens <- list()
gap_low <- list()
rings <- list()
for (f in list.files(file.path(run, "capture"), pattern = "\\.rds$", full.names = TRUE)) {
  scan <- sub("\\.rds$", "", basename(f))
  cap <- readRDS(f)
  inv <- fread(file.path(run, "Inventory", paste0(scan, "_inv.csv")))
  trees <- inv[Class == "tree", .(X, Y, Radius)]
  m <- fread(file.path(run, "metrics", paste0(scan, "_metrics.csv")))

  secs <- system.time(g <- shrub_grid(cap$under, trees))[["elapsed"]]
  stopifnot(identical(g$metrics, shrub_grid(cap$under, trees)$metrics))
  saveRDS(g, file.path(map_dir, paste0(scan, ".rds")))
  p <- shrub_grid_params
  cells <- g$cells

  # the cells of the same grid that hold the current step's shrub points, anywhere and at min_height or more
  cur <- cap$current[Classification == 21 & Z > 0 & X^2 + Y^2 <= p$radius^2]
  cur[, `:=`(cx = as.integer(floor(X / p$res)), cy = as.integer(floor(Y / p$res)))]
  held <- function(d) {
    u <- unique(d[, .(cx, cy, vx = floor(X / 0.02), vy = floor(Y / 0.02), vz = floor(Z / 0.02))])[, .N, .(cx, cy)]
    u[N >= p$min_voxels, .(cx, cy)]
  }
  cells[, `:=`(cur_any = FALSE, cur_high = FALSE)]
  cells[held(cur), on = .(cx, cy), cur_any := TRUE]
  cells[held(cur[Z >= p$min_height]), on = .(cx, cy), cur_high := TRUE]

  # why the grid rejects a current shrub cell: rerun with no stem or trunk points left out, then with no gap rule as well
  miss <- cells[cur_high == TRUE & shrub == FALSE, .(cx, cy)]
  open <- copy(cap$under)[, invStem := FALSE]
  miss[shrub_grid(open)$cells, on = .(cx, cy), no_excl := i.shrub]
  miss[shrub_grid(open, p = modifyList(p, list(max_gap = p$top)))$cells, on = .(cx, cy), no_gap := i.shrub]
  low <- cur[Z >= p$min_height][miss[no_excl == FALSE & no_gap == TRUE], on = .(cx, cy), nomatch = NULL][,
    .(low = min(Z)), .(cx, cy)]
  gap_low[[scan]] <- low

  seen <- sum(cells$seen)
  compare[[scan]] <- data.table(scan = scan, g$metrics, grid_secs = secs,
    current_shrubs_n = m$ShrubsN, current_hull_area_m2 = m$shrubArea,
    current_cover_pct = 100 * sum(cells$cur_any) / seen,
    current_cover_high_pct = 100 * sum(cells$cur_high) / seen,
    grid_cells = sum(cells$shrub), current_high_cells = sum(cells$cur_high),
    both_cells = sum(cells$shrub & cells$cur_high),
    grid_cells_under_1.3m = sum(cells$shrub & cells$height < 1.3 - 1e-9),
    missed_stem_or_trunk = sum(miss$no_excl), missed_gap = sum(!miss$no_excl & miss$no_gap),
    missed_too_few_points = sum(!miss$no_excl & !miss$no_gap),
    inventory_trees = sum(inv$Class == "tree"), inventory_stems = nrow(inv))

  by_ring <- function(cc, variant) {
    cc <- copy(cc)[, ring := cut(sqrt(x^2 + y^2), c(0, 5, 10, 15), labels = c("0-5", "5-10", "10-15"))]
    cc[, .(scan = scan, variant = variant, seen_pct = 100 * mean(seen),
      cover_pct = 100 * sum(shrub) / max(1, sum(seen))), keyby = ring]
  }
  rings[[scan]] <- by_ring(cells, "default")
  for (v in c("min_seen_3", "min_seen_10", "min_voxels_1")) {
    rings[[paste(scan, v)]] <- by_ring(shrub_grid(cap$under, trees, modifyList(p, variants[[v]]))$cells, v)
  }

  for (v in names(variants)) {
    q <- modifyList(shrub_grid_params, variants[[v]])
    sens[[paste(scan, v)]] <- data.table(scan = scan, variant = v, shrub_grid(cap$under, trees, q)$metrics)
  }
  # half the points, as a stand-in for a coarser or more hidden scan
  set.seed(1)
  half <- cap$under[sort(sample(.N, .N %/% 2))]
  sens[[paste(scan, "half_points")]] <- data.table(scan = scan, variant = "half_points", shrub_grid(half, trees)$metrics)
  cat(scan, "done\n")
}

compare <- rbindlist(compare)
sens <- rbindlist(sens)
rings <- rbindlist(rings)
fwrite(compare, file.path(res_dir, "compare.csv"))
fwrite(sens, file.path(res_dir, "sensitivity.csv"))
fwrite(rings, file.path(res_dir, "range_rings.csv"))

# each variant against the default, across scans
base <- sens[variant == "default"]
summary <- sens[variant != "default", {
  b <- base[match(scan, base$scan)]
  .(median_cover = median(cover_pct), median_cover_ratio = median(cover_pct / b$cover_pct),
    rank_cor_cover = cor(cover_pct, b$cover_pct, method = "spearman"),
    median_height_ratio = median(mean_height_m / b$mean_height_m),
    rank_cor_patches = cor(patches_n, b$patches_n, method = "spearman"))
}, by = variant]
fwrite(summary, file.path(res_dir, "sensitivity_summary.csv"))

options(width = 200)
print(compare[, .(scan, seen_pct = round(seen_pct), cover = round(cover_pct, 1), mean_h = round(mean_height_m, 2),
  patches_n, cur_n = current_shrubs_n, cur_hull = round(current_hull_area_m2, 1), cur_cover = round(current_cover_pct, 1),
  grid_cells, cur_cells = current_high_cells, both_cells, secs = round(grid_secs, 1))])
cat("\nmedians\n")
print(compare[, lapply(.SD, median), .SDcols = -"scan"] |> t() |> round(2))
cat("\nshare of all grid shrub cells also held by the current step:", round(sum(compare$both_cells) / sum(compare$grid_cells), 3),
  "\nshare of all current shrub cells also grid shrub:", round(sum(compare$both_cells) / sum(compare$current_high_cells), 3),
  "\nshare of grid shrub cells under 1.3 m:", round(sum(compare$grid_cells_under_1.3m) / sum(compare$grid_cells), 3), "\n")
n_missed <- compare[, sum(missed_stem_or_trunk + missed_gap + missed_too_few_points)]
cat("current shrub cells the grid rejects:", n_missed, "\n  share by reason: stem or trunk",
  round(sum(compare$missed_stem_or_trunk) / n_missed, 3), " gap", round(sum(compare$missed_gap) / n_missed, 3),
  " too few points", round(sum(compare$missed_too_few_points) / n_missed, 3),
  "\n  median height of the lowest current shrub point at or above min_height in the gap cells:",
  round(median(rbindlist(gap_low)$low), 2), "m\n")
rank_cor <- function(a, b) round(cor(compare[[a]], compare[[b]], method = "spearman"), 2)
cat("\nrank correlations across scans\n")
for (v in c("current_cover_pct", "current_shrubs_n", "cover_pct")) {
  cat(" ", v, ": inventory trees", rank_cor(v, "inventory_trees"), " all inventory stems",
    rank_cor(v, "inventory_stems"), "\n")
}
cat("  grid cover with current cover", rank_cor("cover_pct", "current_cover_pct"), "\n")
cat("\nby range (median across scans)\n")
print(rings[, .(seen_pct = median(seen_pct), cover_pct = median(cover_pct)), keyby = .(variant, ring)])
cat("\nsettings against the default\n")
print(summary)
