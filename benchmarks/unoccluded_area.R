# Computes production 1.2.1's unoccluded area for each field scan, and the same ground coverage inside the 10 m field plot.
# Run on the production locked packages.
#
# Usage: Rscript benchmarks/unoccluded_area.R <field_dir> <out.csv> <IntELiMon_1_2_1.R> <production_helpers.R>

suppressMessages({
  library(dplyr); library(data.table); library(rlas); library(lidR); library(TreeLS); library(nabor); library(terra)
})
args <- commandArgs(trailingOnly = TRUE)
source(args[4])
radius <- 15
tmp <- tempfile(fileext = ".las")

rows <- lapply(Sys.glob(file.path(args[1], "*", "ptx", "*.ptx")), function(ptx) {
  production_las(args[3], ptx, tmp, radius)
  las <- classify_ground(readLAS(tmp), csf(TRUE, 0.5, .25, time_step = .65))
  # Same as production nnFilter2
  rnn <- knn(as.matrix(las@data[, .(X, Y, Z)]), k = 3)$nn.dists[, -1]
  las <- filter_poi(las, rowSums(rnn >= 0.05) == 0)
  ground <- filter_poi(las, Classification == 2L)
  thin <- tlsSample(ground, smp.voxelize(1))
  dens <- rasterize_density(thin, res = 1)
  values <- terra::values(dens)[, 1]
  xy <- terra::xyFromCell(dens, seq_along(values))
  dist <- sqrt(xy[, 1]^2 + xy[, 2]^2)
  has_ground <- !is.na(values) & values > 0
  out <- data.table(
    scan = sub("\\.ptx$", "", basename(ptx)), plot = as.integer(strsplit(basename(ptx), "_")[[1]][2]),
    nonocarea = 900 - sum(values == 0, na.rm = TRUE), raster_cells = length(values), zero_cells = sum(values == 0, na.rm = TRUE),
    na_cells = sum(is.na(values)), ground_cells_15m = sum(has_ground & dist <= 15), circle_cells_15m = sum(dist <= 15),
    ground_cells_10m = sum(has_ground & dist <= 10), circle_cells_10m = sum(dist <= 10)
  )
  cat(out$scan, out$nonocarea, out$ground_cells_15m, out$ground_cells_10m, "of", out$circle_cells_10m, "\n")
  rm(las, ground, thin, rnn); invisible(gc())
  out
})
fwrite(rbindlist(rows), args[2])
