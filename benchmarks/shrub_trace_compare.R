# Tests whether beam tracing removes the grid shrub prototype's fall in cover with distance. Run benchmarks/shrub_capture.R
# and benchmarks/shrub_trace.R first.
#
# The test, set before the results were seen: where the scanner stood should not change true cover on average, so a method
# without distance bias has more cover within 5 m than at 10-15 m in about half of the scans, with a median difference near
# zero. The same holds for 0-5 m against 5-10 m. A flat result does not show that the cover level is right.
#
# Usage: Rscript benchmarks/shrub_trace_compare.R <capture run dir> <result dir>
source("benchmarks/shrub_grid.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
run <- args[1]
res_dir <- args[2]
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

interception <- function(tau, beams = 20, hits = 3) {
  list(fill = "interception", min_extinction = tau, min_beams = beams, min_hits = hits)
}
variants <- list(
  no_tracing = NULL,
  seen_5_beams = list(min_beams = 5), seen_20_beams = list(min_beams = 20), seen_100_beams = list(min_beams = 100),
  rate_0.2 = interception(0.2), rate_0.5 = interception(0.5), rate_1 = interception(1), rate_2 = interception(2),
  rate_0.5_5_beams = interception(0.5, 5), rate_0.5_100_beams = interception(0.5, 100),
  rate_0.5_1_hit = interception(0.5, hits = 1)
)

rows <- list()
rings <- list()
checks <- list()
for (f in list.files(file.path(run, "capture"), pattern = "\\.rds$", full.names = TRUE)) {
  scan <- sub("\\.rds$", "", basename(f))
  cap <- readRDS(f)
  beams <- readRDS(file.path(run, "trace", paste0(scan, ".rds")))
  inv <- fread(file.path(run, "Inventory", paste0(scan, "_inv.csv")))
  trees <- inv[Class == "tree", .(X, Y, Radius)]
  p <- shrub_grid_params

  # every captured point is a traced return, so a voxel should not hold more points than beams that entered it
  held <- cap$under[X^2 + Y^2 <= p$radius^2 & Z >= 0 & Z < p$top, .N,
    .(cx = as.integer(floor(X / p$res)), cy = as.integer(floor(Y / p$res)), k = as.integer(floor(Z / p$layer)))]
  held[beams, on = .(cx, cy, k), entered := i.entered]
  held[is.na(entered), entered := 0L]
  checks[[scan]] <- held[, .(scan = scan, points = sum(N), points_over = sum(pmax(0, N - entered)),
    points_unentered = sum(N[entered == 0L]))]

  for (v in names(variants)) {
    q <- modifyList(p, as.list(variants[[v]]))
    secs <- system.time(g <- shrub_grid(cap$under, trees, q, if (v == "no_tracing") NULL else beams))[["elapsed"]]
    rows[[paste(scan, v)]] <- data.table(scan = scan, variant = v, g$metrics, secs = secs)
    cc <- g$cells[, ring := cut(sqrt(x^2 + y^2), c(0, 5, 10, 15), labels = c("0-5", "5-10", "10-15"))]
    rings[[paste(scan, v)]] <- cc[, .(scan = scan, variant = v, cells = .N, seen_n = sum(seen),
      seen_pct = 100 * mean(seen), cover_pct = if (any(seen)) 100 * sum(shrub) / sum(seen) else NA_real_), keyby = ring]
  }
  cat(scan, "done\n")
}

rows <- rbindlist(rows)
rings <- rbindlist(rings)
checks <- rbindlist(checks)
fwrite(rows, file.path(res_dir, "trace_scans.csv"))
fwrite(rings, file.path(res_dir, "trace_rings.csv"))
fwrite(checks, file.path(res_dir, "trace_checks.csv"))

base <- rows[variant == "no_tracing"]
wide <- dcast(rings, scan + variant ~ ring, value.var = "cover_pct")
test <- wide[, .(
  cover_0_5 = median(`0-5`, na.rm = TRUE), cover_5_10 = median(`5-10`, na.rm = TRUE),
  cover_10_15 = median(`10-15`, na.rm = TRUE),
  near_over_far_scans = sum(`0-5` > `10-15`, na.rm = TRUE), near_minus_far = median(`0-5` - `10-15`, na.rm = TRUE),
  near_over_mid_scans = sum(`0-5` > `5-10`, na.rm = TRUE), near_minus_mid = median(`0-5` - `5-10`, na.rm = TRUE),
  scans = sum(!is.na(`0-5`) & !is.na(`10-15`))
), by = variant]
# each site on its own: opposite biases at two sites can cancel in the count over all scans
sites <- wide[, .(near_over_far = sum(`0-5` > `10-15`, na.rm = TRUE), near_minus_far = median(`0-5` - `10-15`, na.rm = TRUE)),
  by = .(variant, site = sub("_.*", "", scan))]
sites <- dcast(sites, variant ~ site, value.var = c("near_over_far", "near_minus_far"))
seen <- dcast(rings[, .(seen = median(seen_pct)), .(variant, ring)], variant ~ ring, value.var = "seen")
setnames(seen, c("variant", "seen_0_5", "seen_5_10", "seen_10_15"))
level <- rows[, {
  b <- base[match(scan, base$scan)]
  .(cover = median(cover_pct), mean_height = median(mean_height_m),
    rank_cor_with_no_tracing = cor(cover_pct, b$cover_pct, method = "spearman"), secs = median(secs))
}, by = variant]
summary <- Reduce(function(a, b) merge(a, b, by = "variant", sort = FALSE), list(test, sites, seen, level))
summary <- summary[match(names(variants), variant)]
fwrite(summary, file.path(res_dir, "trace_summary.csv"))

options(width = 220)
cat("\ncaptured points beyond the beams that entered their voxel:",
  signif(100 * sum(checks$points_over) / sum(checks$points), 2), "%; in voxels no beam entered:",
  signif(100 * sum(checks$points_unentered) / sum(checks$points), 2), "% of", sum(checks$points), "points\n\n")
print(summary[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 2) else x)])
