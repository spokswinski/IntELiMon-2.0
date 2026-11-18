# Compares the outputs of two runs of an IntELiMon pipeline script scan by scan: the metrics, inventory and shrub tables cell by
# cell with no tolerance, the DTM, CHM and fuels rasters value by value, and the LAS file byte for byte. The metric columns
# listed in the optional fourth argument are left out (h_script_name holds the script's own name, which differs between scripts).
#
# Usage: Rscript benchmarks/pipeline_compare.R <output_dir_a> <output_dir_b> <results.csv> [ignored columns, comma separated]

suppressMessages({
  library(data.table); library(terra)
})
args <- commandArgs(trailingOnly = TRUE)
a_dir <- args[1]
b_dir <- args[2]
ignore <- if (length(args) > 3) strsplit(args[4], ",")[[1]] else character()
scans <- sub("_metrics[.]csv$", "", intersect(list.files(file.path(a_dir, "metrics")), list.files(file.path(b_dir, "metrics"))))

table_diff <- function(a, b, drop = character()) {
  if (!file.exists(a) || !file.exists(b)) return(if (file.exists(a) == file.exists(b)) "both missing" else "one missing")
  x <- fread(a, colClasses = "character")
  y <- fread(b, colClasses = "character")
  x <- x[, setdiff(names(x), drop), with = FALSE]
  y <- y[, setdiff(names(y), drop), with = FALSE]
  if (!identical(dim(x), dim(y))) return(sprintf("shape %s vs %s", paste(dim(x), collapse = "x"), paste(dim(y), collapse = "x")))
  if (!identical(names(x), names(y))) return("column names differ")
  bad <- names(x)[!vapply(names(x), function(v) identical(x[[v]], y[[v]]), logical(1))]
  if (length(bad)) paste(length(bad), "columns differ:", paste(head(bad, 8), collapse = " ")) else "identical"
}
raster_diff <- function(a, b) {
  if (!file.exists(a) || !file.exists(b)) return(if (file.exists(a) == file.exists(b)) "both missing" else "one missing")
  x <- rast(a)
  y <- rast(b)
  if (!isTRUE(all.equal(as.vector(ext(x)), as.vector(ext(y)))) || !identical(dim(x), dim(y))) return("grid differs")
  vx <- values(x, mat = FALSE)
  vy <- values(y, mat = FALSE)
  if (identical(is.na(vx), is.na(vy)) && isTRUE(all(vx == vy, na.rm = TRUE))) "identical" else
    sprintf("values differ, largest %.3g", max(abs(vx - vy), na.rm = TRUE))
}
las_diff <- function(a, b) {
  if (!file.exists(a) || !file.exists(b)) return(if (file.exists(a) == file.exists(b)) "both missing" else "one missing")
  if (unname(tools::md5sum(a)) == unname(tools::md5sum(b))) "identical" else "differs"
}

rows <- lapply(scans, function(s) {
  f <- function(...) file.path(..., fsep = "/")
  data.table(scan = s,
             metrics = table_diff(f(a_dir, "metrics", paste0(s, "_metrics.csv")),
                                  f(b_dir, "metrics", paste0(s, "_metrics.csv")), ignore),
             inventory = table_diff(f(a_dir, "Inventory", paste0(s, "_inv.csv")), f(b_dir, "Inventory", paste0(s, "_inv.csv"))),
             shrubs = table_diff(f(a_dir, "Shrubs", paste0(s, ".csv")), f(b_dir, "Shrubs", paste0(s, ".csv"))),
             dtm = raster_diff(f(a_dir, "dtm", paste0(s, "_dtm.tif")), f(b_dir, "dtm", paste0(s, "_dtm.tif"))),
             chm = raster_diff(f(a_dir, "chm", paste0(s, "_chm.tif")), f(b_dir, "chm", paste0(s, "_chm.tif"))),
             fuels = raster_diff(f(a_dir, "Fuels", paste0(s, ".tif")), f(b_dir, "Fuels", paste0(s, ".tif"))),
             las = las_diff(f(a_dir, "las", paste0(s, ".las")), f(b_dir, "las", paste0(s, ".las"))))
})
res <- rbindlist(rows)
fwrite(res, args[3])
print(res)
cat(sprintf("%d scans; all outputs identical on %d\n", nrow(res), sum(apply(res[, -1], 1, function(r) all(r == "identical")))))
