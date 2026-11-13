# Compares every output of the reference and fast production scripts (benchmarks/make_fast_production.py), scan by scan:
# the metrics, inventory and shrub tables cell by cell with no tolerance, the DTM, CHM and fuels rasters value by value, and the
# LAS file byte for byte. Also collects each run's time and process peak memory.
#
# Usage: Rscript benchmarks/fast_compare.R <out_dir> <results.csv> [fast folder name, default fast]

suppressMessages({library(data.table); library(terra)})
args <- commandArgs(trailingOnly = TRUE)
ref_dir <- file.path(args[1], "ref"); fast_dir <- file.path(args[1], if (length(args) > 2) args[3] else "fast")
scans <- sub("\\.csv$", "", intersect(list.files(file.path(ref_dir, "timing")), list.files(file.path(fast_dir, "timing"))))

table_diff <- function(a, b) {
  if (!file.exists(a) || !file.exists(b)) return(if (file.exists(a) == file.exists(b)) "both missing" else "one missing")
  x <- fread(a, colClasses = "character"); y <- fread(b, colClasses = "character")
  if (!identical(dim(x), dim(y))) return(sprintf("shape %s vs %s", paste(dim(x), collapse = "x"), paste(dim(y), collapse = "x")))
  if (!identical(names(x), names(y))) return("column names differ")
  bad <- names(x)[!vapply(names(x), function(v) identical(x[[v]], y[[v]]), logical(1))]
  if (length(bad)) paste(length(bad), "columns differ:", paste(head(bad, 8), collapse = " ")) else "identical"
}
raster_diff <- function(a, b) {
  if (!file.exists(a) || !file.exists(b)) return(if (file.exists(a) == file.exists(b)) "both missing" else "one missing")
  x <- rast(a); y <- rast(b)
  if (!isTRUE(all.equal(as.vector(ext(x)), as.vector(ext(y)))) || !identical(dim(x), dim(y))) return("grid differs")
  vx <- values(x, mat = FALSE); vy <- values(y, mat = FALSE)
  if (identical(is.na(vx), is.na(vy)) && isTRUE(all(vx == vy, na.rm = TRUE))) "identical" else
    sprintf("values differ, largest %.3g", max(abs(vx - vy), na.rm = TRUE))
}

md5 <- function(path) unname(tools::md5sum(path))
rows <- lapply(scans, function(s) {
  tr <- fread(file.path(ref_dir, "timing", paste0(s, ".csv"))); tf <- fread(file.path(fast_dir, "timing", paste0(s, ".csv")))
  f <- function(...) file.path(..., fsep = "/")
  same_las <- md5(f(ref_dir, "las", paste0(s, ".las"))) == md5(f(fast_dir, "las", paste0(s, ".las")))
  data.table(scan = s,
             metrics = table_diff(f(ref_dir, "metrics", paste0(s, "_metrics.csv")), f(fast_dir, "metrics",
                                                                                      paste0(s, "_metrics.csv"))),
             inventory = table_diff(f(ref_dir, "Inventory", paste0(s, "_inv.csv")), f(fast_dir, "Inventory",
                                                                                      paste0(s, "_inv.csv"))),
             shrubs = table_diff(f(ref_dir, "Shrubs", paste0(s, ".csv")), f(fast_dir, "Shrubs", paste0(s, ".csv"))),
             dtm = raster_diff(f(ref_dir, "dtm", paste0(s, "_dtm.tif")), f(fast_dir, "dtm", paste0(s, "_dtm.tif"))),
             chm = raster_diff(f(ref_dir, "chm", paste0(s, "_chm.tif")), f(fast_dir, "chm", paste0(s, "_chm.tif"))),
             fuels = raster_diff(f(ref_dir, "Fuels", paste0(s, ".tif")), f(fast_dir, "Fuels", paste0(s, ".tif"))),
             las = if (same_las) "identical" else "differs",
             ref_secs = round(tr$secs, 1), fast_secs = round(tf$secs, 1), ref_peak_mb = round(tr$peak_mb),
             fast_peak_mb = round(tf$peak_mb))
})
res <- rbindlist(rows)
fwrite(res, args[2])
print(res[, .(scan, metrics, inventory, shrubs, dtm, chm, fuels, las)])
print(res[, .(scan, ref_secs, fast_secs, ref_peak_mb, fast_peak_mb)])
cat(sprintf("%d scans; median time %.1f s -> %.1f s; median peak %.0f MB -> %.0f MB; largest peak %.0f MB -> %.0f MB\n",
            nrow(res),
            median(res$ref_secs), median(res$fast_secs), median(res$ref_peak_mb), median(res$fast_peak_mb), max(res$ref_peak_mb),
            max(res$fast_peak_mb)))
