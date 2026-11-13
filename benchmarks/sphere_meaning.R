# Traces what each production s_* height stratum really samples. For each voxel production reads, this
# compares its assumed position with the true position of the same pulses and range shell.
# Heights use the reference DTM without production's LAS rounding, so stratum counts are approximate.
#
# Usage: Rscript benchmarks/sphere_meaning.R <output.csv> <scan.ptx> <reference.rds> [<scan.ptx> <reference.rds> ...]

suppressMessages({library(IntELiMon); library(terra); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
results <- list()
for (k in seq(2, length(args), by = 2)) {
  counts <- ptx_counts(args[k])
  ref <- readRDS(args[k + 1])
  surface <- IntELiMon:::terrain_surface(terra::unwrap(ref$dtm))
  dirs <- cell_directions(counts)
  g <- as.data.table(ref$grid)
  g[, assumed_hag := z - IntELiMon:::terrain_height(surface, x, y)]
  g <- g[assumed_hag > 0]
  g[, stratum := cut(assumed_hag, c(0, 0.5, 1, 1.5, 2, 40), labels = paste0("l", 1:5))]
  g <- g[!is.na(stratum)]

  # Production's raster position back to the scan cell, as in legacy_proportions
  res_x <- 360 / counts$n_col * counts$agg_factor
  res_y <- 150 / counts$n_row * counts$agg_factor
  g[, col := as.integer(round((t + 180) / res_x + 0.5))]
  g[, row := nrow(counts$pulses) + 1L - as.integer(round((90 - p) / res_y + 0.5))]
  cell <- cbind(g$row, g$col)
  g[, `:=`(ux = dirs$ux[cell], uy = dirs$uy[cell], uz = dirs$uz[cell])]
  g[, true_el := asin(uz) * 180 / pi]
  g[, true_hag := r * uz - IntELiMon:::terrain_height(surface, r * ux, r * uy)]
  g[, true_horizontal := r * sqrt(ux^2 + uy^2)]
  g[, has_hits := data > 0 & data < 11]
  g[is.na(has_hits), has_hits := FALSE]

  summarize_stratum <- function(d, label) {
    prop <- fifelse(d$data < 11, d$data, 0)
    data.table(
      scan = basename(args[k]), stratum = label, voxels = nrow(d),
      assumed_p_median = median(d$p), true_el_p10 = quantile(d$true_el, 0.1), true_el_median = median(d$true_el),
      true_el_p90 = quantile(d$true_el, 0.9), range_median = median(d$r),
      true_below_ground_per = mean(d$true_hag <= 0) * 100,
      true_same_stratum_per = mean(d$true_hag > d$lo & d$true_hag <= d$hi) * 100,
      true_beyond_plot_per = mean(d$true_horizontal > 15) * 100,
      hit_voxels_per = mean(d$has_hits) * 100,
      prop_near_ground_per = sum(prop[abs(d$true_hag) <= 0.5]) / max(sum(prop), 1e-9) * 100,
      prop_above_2m_per = sum(prop[d$true_hag > 2]) / max(sum(prop), 1e-9) * 100
    )
  }
  bounds <- data.table(stratum = paste0("l", 1:5), lo = c(0, 0.5, 1, 1.5, 2), hi = c(0.5, 1, 1.5, 2, 40))
  g <- bounds[g, on = "stratum"]
  results[[k]] <- rbindlist(lapply(paste0("l", 1:5), function(s) summarize_stratum(g[stratum == s], s)))
  cat(basename(args[k]), "scanner height about", round(-IntELiMon:::terrain_height(surface, 0, 0), 2), "m\n")
}
out <- rbindlist(results)
fwrite(out, args[1])
print(out[, -c("assumed_p_median")], digits = 3)
