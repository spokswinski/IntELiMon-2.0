# Measures each arbor instance for sorting instances into trees, saplings and shrubs. A circle is found in three layers
# only to judge shape, and no DBH comes from it.
#   ring_share  median share of a layer's points within 1.5 cm of its best circle, high for a trunk of any size
#   arc         median angle covered by those points, in degrees
#   radius_cv   spread of the circle radius across layers, relative to its median, low for a real trunk
#   width_m     95th percentile distance across the on-circle points at DBH, a lower limit on diameter from one scan
#   climb_h     height reached following wood points upward from the DBH circle, with gaps of up to 1 m, which recovers
#               instances arbor cut short without borrowing the overstory above a shrub
#   height_inst top of the instance
#
# Usage: Rscript benchmarks/arbor_stem_shape.R <run_dir> <out.csv> [instances.rds, default arbor.rds]

args <- commandArgs(trailingOnly = TRUE)
instances_file <- if (length(args) > 2) args[3] else "arbor.rds"
layers <- list(c(0.7, 1.05), c(1.05, 1.55), c(1.55, 2.0))
ring_tol <- 0.015
draws <- 300L
sub_n <- 300L
set.seed(1)

best_circle <- function(x, y) {
  if (length(x) < 5L) return(NULL)
  if (length(x) > sub_n) { keep <- sample.int(length(x), sub_n); x <- x[keep]; y <- y[keep] }
  n <- length(x)
  i <- sample.int(n, draws, TRUE); j <- sample.int(n, draws, TRUE); k <- sample.int(n, draws, TRUE)
  d <- 2 * (x[i] * (y[j] - y[k]) + x[j] * (y[k] - y[i]) + x[k] * (y[i] - y[j]))
  s_i <- x[i]^2 + y[i]^2; s_j <- x[j]^2 + y[j]^2; s_k <- x[k]^2 + y[k]^2
  cx <- (s_i * (y[j] - y[k]) + s_j * (y[k] - y[i]) + s_k * (y[i] - y[j])) / d
  cy <- (s_i * (x[k] - x[j]) + s_j * (x[i] - x[k]) + s_k * (x[j] - x[i])) / d
  r <- sqrt((x[i] - cx)^2 + (y[i] - cy)^2)
  ok <- which(is.finite(r) & r >= 0.01 & r <= 0.7)
  if (!length(ok)) return(NULL)
  score <- vapply(ok, function(m) sum(abs(sqrt((x - cx[m])^2 + (y - cy[m])^2) - r[m]) <= ring_tol), 0L)
  m <- ok[which.max(score)]
  on <- abs(sqrt((x - cx[m])^2 + (y - cy[m])^2) - r[m]) <= ring_tol
  a <- sort(atan2(y[on] - cy[m], x[on] - cx[m]))
  arc <- if (length(a) < 2L) 0 else (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
  width <- if (sum(on) < 2L) 0 else as.numeric(stats::quantile(stats::dist(cbind(x[on], y[on])), 0.95))
  list(share = mean(on), r = r[m], arc = arc, width = width, x = mean(x[on]), y = mean(y[on]))
}

# Follows wood points upward in 0.5 m layers, stopping after 1 m with nothing near the last position
climb <- function(wood, x, y, start, reach) {
  top <- start
  z <- start
  while (z < 60) {
    l <- wood[wood$hag > z & wood$hag <= z + 0.5, ]
    near <- sqrt((l$X - x)^2 + (l$Y - y)^2) <= reach
    if (any(near)) {
      x <- stats::median(l$X[near]); y <- stats::median(l$Y[near])
      top <- max(l$hag[near])
    } else if (z - top >= 1) {
      break
    }
    z <- z + 0.5
  }
  top
}

measure <- function(p, plot) {
  p <- p[!is.na(p$hag), ]
  ids <- sort(unique(p$treeID[!is.na(p$treeID) & p$treeID > 0]))
  wood_all <- p[p$foliage == 0L & p$hag > 1, ]
  rows <- lapply(ids, function(id) {
    m <- p[!is.na(p$treeID) & p$treeID == id, ]
    h <- max(m$hag)
    if (h < 1.3) return(NULL)
    fits <- lapply(layers, function(l) {
      s <- m[m$hag > l[1] & m$hag < l[2], ]
      best_circle(s$X, s$Y)
    })
    dbh_fit <- fits[[2]]
    if (is.null(dbh_fit)) return(NULL)
    got <- Filter(Negate(is.null), fits)
    r <- vapply(got, `[[`, 0, "r")
    near <- abs(wood_all$X - dbh_fit$x) < 6 & abs(wood_all$Y - dbh_fit$y) < 6
    data.frame(plot = plot, TreeID = id, height_inst = h, base = min(m$hag),
               ring_share = stats::median(vapply(got, `[[`, 0, "share")), arc = stats::median(vapply(got, `[[`, 0, "arc")),
               radius_cv = if (length(r) > 1L) stats::sd(r) / stats::median(r) else NA_real_, width_m = dbh_fit$width,
               climb_h = max(h, climb(wood_all[near, ], dbh_fit$x, dbh_fit$y, 1.55, max(0.3, 1.5 * dbh_fit$width))))
  })
  do.call(rbind, rows)
}

dirs <- list.dirs(args[1], recursive = FALSE)
out <- do.call(rbind, lapply(dirs, function(d) {
  plot <- as.integer(strsplit(basename(d), "_")[[1]][2])
  path <- file.path(d, instances_file)
  if (!file.exists(path)) { cat("ERROR", basename(d), "has no", instances_file, "\n"); return(NULL) }
  r <- measure(as.data.frame(readRDS(path)$points), plot)
  cat(basename(d), nrow(r), "instances\n")
  r
}))
utils::write.csv(out, args[2], row.names = FALSE)
