# Times each ported TreeLS step of production 1.2.1's chain on one scan and records memory: the R heap high-water mark per step
# (gc "max used", which misses C++ allocations) and the process peak working set at the end. Writes the outputs to an .rds so a
# faster version can be checked against them for identical results.
#
# Usage: Rscript benchmarks/stem_chain_profile.R <input.las> <IntELiMon_1_2_1.R> <production_helpers.R> <out.rds> [threads]

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
threads <- if (length(args) > 4) as.integer(args[5]) else NA
source(args[3])
load_production(args[2], c("las2xyz", "nnFilter2"))
pass_threads <- function(f, ...) if (!is.na(threads) && "threads" %in% names(formals(f))) f(..., threads = threads) else f(...)

rows <- list()
step <- function(label, expr) {
  invisible(gc(reset = TRUE)); before <- sum(gc()[, 2])
  t0 <- Sys.time(); value <- force(expr); secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  g <- gc(); rows[[length(rows) + 1]] <<- data.table(step = label, secs = round(secs, 2),
                                                     r_heap_peak_mb = round(sum(g[, 6]) - before))
  value
}

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las, lasCls); invisible(gc())
cat("normalized points", npoints(las_norm), "\n")
peak_ws <- function() {
  cmd <- sprintf("(Get-Process -Id %d).PeakWorkingSet64", Sys.getpid())
  suppressWarnings(as.numeric(system2("powershell", c("-NoProfile", "-Command", shQuote(cmd)), stdout = TRUE))) / 2^20
}
peak_before <- peak_ws()

thin <- step("voxel thinning 2 cm", tls_voxel_sample(las_norm, 0.02))
m <- step("point metrics, stems", pass_threads(tls_point_metrics, thin, 25, c(16, 11)))
f <- filter_poi(m, Verticality > 80, Verticality < 95, Eigentropy < .03)
map <- step("tree map", tls_tree_map(f, min_h = 2, max_h = 4, min_votes = 1))
tp <- step("tree points", pass_threads(tls_tree_points, las_norm, map))
sp <- step("stem points", pass_threads(tls_stem_points, tp, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1))
set.seed(1); inv <- step("inventory", tls_inventory(sp))
set.seed(1); inv_rule <- step("inventory with span rule", tls_inventory(sp, span_rule = TRUE))
veg <- filter_poi(sp, Z > 0L, Z < 3L)
fm <- step("point metrics, fuels", pass_threads(tls_point_metrics, veg, 25, c(6, 7, 17, 16, 22)))

prof <- rbindlist(rows)
peak <- peak_ws() * 2^20
print(prof)
cat(sprintf("process peak before the TreeLS steps %.0f MB\n", peak_before))
cat(sprintf("total %.1f s; process peak working set %.0f MB; points: thin %d, fuels %d\n", sum(prof$secs), peak / 2^20,
            npoints(thin), npoints(veg)))
saveRDS(list(prof = prof, peak_mb = peak / 2^20, peak_before_mb = peak_before,
             thin = thin@data[, .(X, Y, Z)], m = m@data[, .(Verticality, Eigentropy)], map = map@data, tree = tp@data$TreeID,
             stem = sp@data[, .(Stem, Segment, Radius, Votes)], inv = inv, inv_rule = inv_rule,
             fm = fm@data[, .(Linearity, Planarity, ZRange, Verticality, EigenRatio2d)]), args[4])
