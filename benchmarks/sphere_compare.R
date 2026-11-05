# Checks the new spherical engine against a saved production reference (benchmarks/sphere_reference.R),
# then reports the effect of correcting the voxel geometry and method. Run on the production locked
# packages so the terrain and LAS steps match.
#
# Usage: Rscript benchmarks/sphere_compare.R <scan.ptx> <reference.rds> <output_prefix>

suppressMessages({library(IntELiMon); library(terra); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
ref <- readRDS(args[2])
dtm <- terra::unwrap(ref$dtm)
timer <- list()
timed <- function(label, expr) {
  t0 <- Sys.time()
  value <- force(expr)
  timer[[label]] <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  value
}

invisible(gc(reset = TRUE))
counts <- timed("read and count", ptx_counts(args[1]))
gc_counts <- sum(gc()[, 6])
shape <- timed("legacy proportions", legacy_proportions(counts))
legacy <- timed("legacy metrics", legacy_sphere_metrics(counts, dtm))
gc_legacy <- sum(gc()[, 6])
measured <- timed("geometry only", legacy_sphere_metrics(counts, dtm, geometry = "measured"))
voxels <- timed("voxels", sphere_voxels(counts, dtm))
new <- timed("summary", summarize_voxels(voxels))
gc_all <- sum(gc()[, 6])

ref_prop <- ref$prop[, , -1]
cat("per_gap", counts$per_gap, "reference", ref$per_gap$per_gap, "\n")
cat("gaps layer identical:", identical(unname(shape$gaps), unname(ref$prop[, , 1] * 1)), "\n")
cat("proportions identical:", identical(is.na(shape$prop), unname(is.na(ref_prop))),
    "max difference:", max(abs(shape$prop - unname(ref_prop)), na.rm = TRUE), "\n")
ref_values <- unlist(ref$metrics)
new_values <- unlist(legacy)[names(ref_values)]
diffs <- abs(new_values - ref_values)
cat(sprintf("s_* metrics: %d of %d exact, largest difference %.3g\n", sum(diffs == 0), length(diffs), max(diffs)))
if (any(diffs != 0)) print(head(sort(diffs[diffs != 0], decreasing = TRUE), 10))

cat(sprintf("R heap peak MB: counts %.0f, with legacy metrics %.0f, with all %.0f\n", gc_counts, gc_legacy, gc_all))
cat("voxels:", nrow(voxels), "\n")
print(round(unlist(timer), 2))
print(voxels[, .(n = .N, volume = sum(volume)), by = status])

compare <- data.table(metric = names(ref_values), production = ref_values,
                      geometry_only = unlist(measured)[names(ref_values)])
fwrite(compare, paste0(args[3], "_geometry.csv"))
fwrite(melt(new, measure.vars = names(new))[, .(metric = variable, value)], paste0(args[3], "_voxels.csv"))
fwrite(data.table(step = names(timer), secs = unlist(timer)), paste0(args[3], "_time.csv"))
print(compare[grepl("na_per|zero_per", metric)], digits = 4)
print(melt(new, measure.vars = names(new))[grepl("unobserved|empty|occupied|pai|pad_mn", variable)], digits = 4)
