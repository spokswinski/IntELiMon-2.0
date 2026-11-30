# Can the grid shrub prototype use what the pipeline already computes, in place of its own beam tracer and visibility?
#
# 1. Ray counts. ptx_counts() and sphere_voxels() give, for each 10 x 10 block of pulses and each 1 m step in range, the
#    pulses entering and the returns. Each of those voxels is cut into four 0.25 m pieces along its middle ray, and each
#    piece adds its entering pulses, and that many times 0.25 m of beam length, to the grid voxel it falls in. That gives the
#    table shrub_grid() takes from the tracer. Vegetation returns still come from the point cloud, and the rules are
#    unchanged.
# 2. Adjusted area. The pipeline's nonocarea is one area for the plot: the 1 m cells with a ground point. It is also tried
#    here by distance ring, with the same rule, as the area the grid's shrub cells are divided by.
#
# The distance test is that of benchmarks/shrub_trace_compare.R. Run shrub_capture.R and shrub_trace.R first.
#
# Usage: Rscript benchmarks/shrub_reuse.R <capture run dir> <ptx dir> <result dir>
suppressMessages(library(IntELiMon))
source("benchmarks/shrub_grid.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
run <- args[1]
res_dir <- args[3]
rates <- c(0.2, 0.5, 1)
p <- shrub_grid_params

# the pipeline's ray counts in the tracer's form
from_sphere <- function(vox, dtm) {
  pieces <- vox[entering > 0L, .(X, Y, Z, entering, range = sqrt(X^2 + Y^2 + Z^2))]
  pieces <- pieces[rep(seq_len(.N), each = 4L)]
  pieces[, along := (range + rep(c(-0.375, -0.125, 0.125, 0.375), length.out = .N)) / range]
  pieces[, `:=`(X = X * along, Y = Y * along, Z = Z * along)]
  ground <- terra::extract(dtm, cbind(pieces$X, pieces$Y))[, 1]
  pieces[, h := Z - ground]
  pieces <- pieces[!is.na(h) & h >= 0 & h < p$top]
  pieces[, .(entered = sum(entering), path = sum(entering) * 0.25),
    .(cx = as.integer(floor(X / p$res)), cy = as.integer(floor(Y / p$res)), k = as.integer(floor(h / p$layer)))]
}

ring_of <- function(x, y) cut(sqrt(x^2 + y^2), c(0, 5, 10, 15), labels = c("0-5", "5-10", "10-15"))

rings <- list()
agree <- list()
timing <- list()
area <- list()
for (f in list.files(file.path(run, "capture"), pattern = "\\.rds$", full.names = TRUE)) {
  scan <- sub("\\.rds$", "", basename(f))
  cap <- readRDS(f)
  traced <- readRDS(file.path(run, "trace", paste0(scan, ".rds")))
  trees <- fread(file.path(run, "Inventory", paste0(scan, "_inv.csv")))[Class == "tree", .(X, Y, Radius)]
  dtm <- terra::rast(file.path(run, "dtm", paste0(scan, "_dtm.tif")))
  t_counts <- system.time(counts <- ptx_counts(file.path(args[2], paste0(scan, ".ptx")), agg_factor = 10, bin_res = 1,
    max_range = 40))[["elapsed"]]
  t_vox <- system.time(vox <- sphere_voxels(counts, dtm, clip_radius = p$radius))[["elapsed"]]
  t_map <- system.time(reused <- from_sphere(vox, dtm))[["elapsed"]]
  timing[[scan]] <- data.table(scan = scan, counts_s = t_counts, sphere_voxels_s = t_vox, to_grid_s = t_map)
  rm(counts, vox)

  for (rate in rates) {
    q <- modifyList(p, list(fill = "interception", min_extinction = rate))
    a <- shrub_grid(cap$under, trees, q, traced)$cells
    b <- shrub_grid(cap$under, trees, q, reused)$cells
    for (src in c("tracer", "pipeline_counts")) {
      cells <- copy(if (src == "tracer") a else b)[, ring := ring_of(x, y)]
      rings[[paste(scan, rate, src)]] <- cells[, .(scan = scan, source = src, rate = rate, seen_pct = 100 * mean(seen),
        cover_pct = if (any(seen)) 100 * sum(shrub) / sum(seen) else NA_real_), keyby = ring]
    }
    agree[[paste(scan, rate)]] <- data.table(scan = scan, rate = rate, tracer_cells = sum(a$shrub),
      reused_cells = sum(b$shrub), both = sum(a$shrub & b$shrub),
      tracer_cover = 100 * sum(a$shrub) / sum(a$seen), reused_cover = 100 * sum(b$shrub) / sum(b$seen))
  }

  # the pipeline's area rule on the grid without tracing: 1 m cells holding a ground-class point
  cells <- shrub_grid(cap$under, trees)$cells[, ring := ring_of(x, y)]
  ground1 <- unique(cap$under[ground == TRUE & X^2 + Y^2 <= p$radius^2, .(gx = floor(X), gy = floor(Y))])
  cells[, `:=`(gx = floor(x), gy = floor(y), has_ground = FALSE)]
  cells[ground1, on = .(gx, gy), has_ground := TRUE]
  # every shrub cell counts, with or without ground under it, as shrub area divided by nonocarea would count it
  area[[scan]] <- cells[, .(scan = scan, ground_area_pct = 100 * mean(has_ground),
    cover_pct = if (any(has_ground)) 100 * sum(shrub) / sum(has_ground) else NA_real_), keyby = ring]
  cat(scan, "done\n")
}

rings <- rbindlist(rings)
agree <- rbindlist(agree)
timing <- rbindlist(timing)
area <- rbindlist(area)
fwrite(rings, file.path(res_dir, "reuse_rings.csv"))
fwrite(agree, file.path(res_dir, "reuse_agreement.csv"))
fwrite(timing, file.path(res_dir, "reuse_timing.csv"))
fwrite(area, file.path(res_dir, "reuse_area_rings.csv"))

test <- function(wide) {
  wide[, .(c0_5 = median(`0-5`), c5_10 = median(`5-10`), c10_15 = median(`10-15`),
    GAFSQ_near_over_far = sum((`0-5` > `10-15`)[site == "GAFSQ"]), SCSRF_near_over_far = sum((`0-5` > `10-15`)[site == "SCSRF"]),
    GAFSQ_near_minus_far = median((`0-5` - `10-15`)[site == "GAFSQ"]),
    SCSRF_near_minus_far = median((`0-5` - `10-15`)[site == "SCSRF"])), by = setdiff(names(wide), c("scan", "site", "0-5",
    "5-10", "10-15"))]
}
options(width = 200)
wide <- dcast(rings, scan + source + rate ~ ring, value.var = "cover_pct")[, site := sub("_.*", "", scan)]
cat("\nhit rate rule: cover by ring, and the distance test by site\n")
print(test(wide)[order(rate, source)])
cat("\noutermost ring seen (%), median:\n")
print(rings[ring == "10-15", .(seen = median(seen_pct)), keyby = .(source, rate)])
cat("\nagreement with the tracer's shrub cells, all scans pooled\n")
print(agree[, .(tracer_cells_found_pct = round(100 * sum(both) / sum(tracer_cells), 1),
  reused_cells_also_traced_pct = round(100 * sum(both) / sum(reused_cells), 1),
  median_tracer_cover = round(median(tracer_cover), 1), median_reused_cover = round(median(reused_cover), 1),
  rank_cor_cover = round(cor(tracer_cover, reused_cover, method = "spearman"), 2)), keyby = rate])
cat("\nmedian seconds: ptx_counts", median(timing$counts_s), " sphere_voxels", median(timing$sphere_voxels_s),
  " (both already in the pipeline)  extra step to grid", median(timing$to_grid_s), "\n")
cat("\narea rule (1 m cells with a ground point) as the divisor, grid without tracing\n")
wa <- dcast(area, scan ~ ring, value.var = "cover_pct")[, site := sub("_.*", "", scan)]
print(test(wa))
print(area[, .(ground_area_pct = median(ground_area_pct)), keyby = ring])
