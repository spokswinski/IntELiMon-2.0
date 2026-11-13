# Draws the sampled stems for labelling, six to a sheet. Each stem gets two side views, with its arbor instance in red,
# and a top view of the DBH slice with the fitted circle. Nothing on a sheet shows whether a stem matched the field.
#
# Usage: Rscript benchmarks/arbor_extra_sheets.R <to_render.csv> <run_dir> <sheet_dir>

args <- commandArgs(trailingOnly = TRUE)
sample <- utils::read.csv(args[1])
sample <- sample[order(sample$blind_id), ]
dir.create(args[3], recursive = TRUE, showWarnings = FALSE)
side_m <- 2.5
slice <- c(1.05, 1.55)
per_sheet <- 6
scans <- list.dirs(args[2], recursive = FALSE)
cache <- new.env()

points_for <- function(plot) {
  key <- as.character(plot)
  if (is.null(cache[[key]])) {
    if (length(ls(cache)) > 1) rm(list = ls(cache), envir = cache)
    cache[[key]] <- as.data.frame(readRDS(grep(paste0("_", plot, "_"), scans, value = TRUE) |>
                                            file.path("arbor.rds"))$points)
  }
  cache[[key]]
}

draw_stem <- function(s) {
  pts <- points_for(s$plot)
  near <- pts[abs(pts$X - s$x) < side_m & abs(pts$Y - s$y) < side_m & !is.na(pts$hag) & pts$hag > -0.2, ]
  mine <- !is.na(near$treeID) & near$treeID == s$TreeID
  top <- max(c(near$hag[mine], 6)) + 0.5
  base <- if (any(mine)) min(near$hag[mine]) else NA
  title <- sprintf("#%d  fit %.1f cm  H %.1f  arc %.0f  n %d  base %.1f  next %.1f m", s$blind_id, s$dbh, s$height, s$arc,
                   s$n_slice, base, s$nearest_stem_m)
  for (axis in c("X", "Y")) {
    other <- if (axis == "X") "Y" else "X"
    band <- abs(near[[other]] - s[[tolower(other)]]) < 1
    graphics::plot(near[[axis]][band & !mine] - s[[tolower(axis)]], near$hag[band & !mine], pch = ".", col = "grey55",
                   xlim = c(-side_m, side_m), ylim = c(-0.2, top), xlab = axis, ylab = "height", main = title, cex.main = 0.85)
    graphics::points(near[[axis]][band & mine] - s[[tolower(axis)]], near$hag[band & mine], pch = ".", col = "red")
    title <- ""
  }
  flat <- near[near$hag > slice[1] & near$hag < slice[2] & abs(near$X - s$x) < 1 & abs(near$Y - s$y) < 1, ]
  graphics::plot(flat$X - s$x, flat$Y - s$y, pch = 20, cex = 0.35, asp = 1, xlim = c(-0.8, 0.8), ylim = c(-0.8, 0.8),
                 col = ifelse(flat$treeID == s$TreeID, "red", "grey40"), xlab = "DBH slice", ylab = "")
  angle <- seq(0, 2 * pi, length.out = 100)
  graphics::lines(s$dbh / 200 * cos(angle), s$dbh / 200 * sin(angle), col = "blue", lwd = 1.5)
}

for (start in seq(1, nrow(sample), by = per_sheet)) {
  rows <- sample[start:min(start + per_sheet - 1, nrow(sample)), ]
  grDevices::png(file.path(args[3], sprintf("sheet_%02d.png", (start - 1) / per_sheet + 1)), width = 1800, height = 1500,
                 res = 110)
  graphics::par(mfrow = c(3, 6), mar = c(3, 3, 2, 0.5), mgp = c(1.8, 0.5, 0))
  for (i in seq_len(nrow(rows))) draw_stem(rows[i, ])
  grDevices::dev.off()
}
cat("done\n")
