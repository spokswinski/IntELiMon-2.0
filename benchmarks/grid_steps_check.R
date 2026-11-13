# Checks the grid versions of two steps against the code they replace, on the raw LAS files a production run writes (outDir/las),
# and times both:
#
#   noise test     .nn_grid_keep (points counted on a grid)       against .nn_within_keep (libnabo search, as nabor::knn)
#   box counts     .tls_voxel_counts (voxel sizes in parallel)    against sum(.tls_thin_xyz()) per size
#
# The noise test is compared for production's two filters (n = 2 and n = 15 at 5 cm) and at 2 cm and 10 cm, point by point.
#
# Usage: Rscript benchmarks/grid_steps_check.R <las_dir> <results.csv> [scan regex] [threads]

suppressMessages({
  library(lidR); library(data.table); library(IntELiMon)
})
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], "[.]las$", full.names = TRUE)
if (length(args) > 2) files <- grep(args[3], files, value = TRUE)
threads <- if (length(args) > 3) as.integer(args[4]) else get_lidr_threads()
lengths <- c(0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2)
timed <- function(expr) {
  t0 <- Sys.time(); v <- force(expr)
  list(v = v, s = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

rows <- lapply(files, function(f) {
  d <- readLAS(f, select = "xyz")@data
  out <- data.table(scan = sub("[.]las$", "", basename(f)), points = nrow(d))
  for (case in list(c(2, 0.05), c(15, 0.05), c(2, 0.02), c(2, 0.1))) {
    n <- as.integer(case[1]); thr <- case[2]
    a <- timed(IntELiMon:::.nn_within_keep(d$X, d$Y, d$Z, n, thr, threads))
    b <- timed(IntELiMon:::.nn_grid_keep(d$X, d$Y, d$Z, n, thr, threads))
    tag <- sprintf("n%d_%gcm", n, thr * 100)
    cols <- paste0(tag, c("_same", "_removed", "_search_s", "_grid_s"))
    out[, (cols) := list(identical(a$v, b$v), sum(!a$v), round(a$s, 2), round(b$s, 2))]
  }
  a <- timed(vapply(lengths, function(s) sum(IntELiMon:::.tls_thin_xyz(d$X, d$Y, d$Z, s)), numeric(1)))
  b <- timed(IntELiMon:::.tls_voxel_counts(d$X, d$Y, d$Z, lengths, threads))
  out[, c("box_same", "box_serial_s", "box_parallel_s") := list(isTRUE(all(a$v == b$v)), round(a$s, 2), round(b$s, 2))]
  print(out)
  out
})
res <- rbindlist(rows)
fwrite(res, args[2])
same <- grep("_same$", names(res), value = TRUE)
cat(sprintf("%d scans; every comparison identical: %s\n", nrow(res), all(unlist(res[, ..same]))))
