# Computes production 1.2.1's fDim and fInt for each field scan, with alternatives that may describe patchiness better.
# Run on the production locked packages.
#
#   fDim, fInt       production's box-count fit, 2 cm to 51.2 m boxes
#   fDim_local       the same fit, limited to 0.1-1.6 m boxes
#   lac_*            lacunarity of occupied 10 cm voxels in 1 m columns, by height layer above ground
#   empty_*          share of 1 m columns inside 15 m with no occupied voxel in that layer
#
# Usage: Rscript benchmarks/fractal_metrics.R <field_dir> <out.csv> <IntELiMon_1_2_1.R> <production_helpers.R>

suppressMessages({
  library(dplyr); library(data.table); library(rlas); library(lidR); library(TreeLS); library(nabor); library(terra)
})
args <- commandArgs(trailingOnly = TRUE)
source(args[4])
load_production(args[3], c("boxcount", "nnFilter2", "las2xyz"))
radius <- 15
lengths <- c(0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2)
tmp <- tempfile(fileext = ".las")

patchiness <- function(vox, low, high, label) {
  layer <- vox[Z > low & Z <= high]
  layer[, `:=`(cx = floor(X), cy = floor(Y))]
  counts <- layer[, .N, by = .(cx, cy)]
  all_cells <- CJ(cx = -15:14, cy = -15:14)[(cx + 0.5)^2 + (cy + 0.5)^2 <= radius^2]
  values <- counts[all_cells, on = .(cx, cy)]$N
  values[is.na(values)] <- 0
  out <- list(var(values) / mean(values)^2 + 1, mean(values == 0))
  names(out) <- paste0(c("lac_", "empty_"), label)
  out
}

rows <- lapply(Sys.glob(file.path(args[1], "*", "ptx", "*.ptx")), function(ptx) {
  production_las(args[3], ptx, tmp, radius)
  las <- classify_ground(readLAS(tmp), csf(TRUE, 0.5, .25, time_step = .65))
  dtm <- rasterize_terrain(las, res = .25, pkg = "terra")
  counts <- boxcount(las, lengths)
  fit <- lm(log10(counts) ~ log10(1 / lengths^3))
  local <- lengths >= 0.1 & lengths <= 1.6
  local_fit <- lm(log10(counts[local]) ~ log10(1 / lengths[local]))
  norm <- tlsNormalize2(nnFilter2(las), dtm, min_res = 0.5, keep_ground = TRUE)
  vox <- as.data.table(tlsSample(filter_poi(norm, Z >= 0L), smp.voxelize(0.1))@data[, .(X, Y, Z)])
  out <- c(list(scan = sub("\\.ptx$", "", basename(ptx)), plot = as.integer(strsplit(basename(ptx), "_")[[1]][2]),
                points = npoints(las), voxels_2cm = counts[1], voxels_10cm = counts[3],
                fDim = as.numeric(coef(fit)[2]), fInt = as.numeric(coef(fit)[1]), fDim_local = as.numeric(coef(local_fit)[2])),
           patchiness(vox, 0.25, 3, "0_3"), patchiness(vox, 1, 3, "1_3"), patchiness(vox, 3, 9, "3_9"))
  cat(out$scan, round(out$fDim, 4), round(out$fInt, 3), round(out$fDim_local, 3), round(out$lac_1_3, 2), "\n")
  rm(las, norm, vox); invisible(gc())
  as.data.table(out)
})
fwrite(rbindlist(rows), args[2])
