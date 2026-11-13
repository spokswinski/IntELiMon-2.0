# Per-step timing of the legacy IntELiMon pipeline on one real scan.
# The legacy script is parsed, not edited: its setup block runs with inDir/outDir redirected,
# then each top-level statement of its for-loop body runs under a timer.
#
# Usage: Rscript benchmarks/profile_legacy.R <scan.ptx> <work_dir> <results.csv>

args <- commandArgs(trailingOnly = TRUE)
scan_path <- normalizePath(args[1], winslash = "/")
work_dir <- args[2]
results_csv <- args[3]

legacy_path <- "legacy/IntELiMon_1_2_0_home_version.R"
results_csv <- file.path(normalizePath(dirname(results_csv), winslash = "/"), basename(results_csv))

in_dir <- file.path(work_dir, "in")
out_dir <- file.path(work_dir, "out")
dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
in_dir <- normalizePath(in_dir, winslash = "/")
out_dir <- normalizePath(out_dir, winslash = "/")
file.copy(scan_path, in_dir, overwrite = TRUE)

src <- readLines(legacy_path, warn = FALSE)
src <- sub("^\\s*inDir <-.*", sprintf("inDir <- \"%s\"", in_dir), src)
src <- sub("^\\s*outDir <-.*", sprintf("outDir <- \"%s\"", out_dir), src)
exprs <- parse(text = src, keep.source = TRUE)
refs <- attr(exprs, "srcref")

is_loop <- vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("for")), logical(1))
for (i in which(!is_loop)) eval(exprs[[i]], envir = globalenv())

# The legacy script calls tlsNormalize() from upstream TreeLS, but the spokswinski/TreeLS fork
# only exports tlsNormalize2(las, dtm, ...). Fall back to it so the fork can run the script.
# Results then normalize against the CSF DTM, unlike a run on upstream TreeLS.
if (!exists("tlsNormalize")) {
  tlsNormalize <- function(las, min_res, keep_ground) {
    TreeLS::tlsNormalize2(las, dtm, min_res = min_res, keep_ground = keep_ground)
  }
}

# nnFilter3() calls an unqualified knn(), which lidR masks after nabor loads, so the script
# stops with "Argument is not a LAS object". Point it back at nabor, as the FWS copy does.
knn <- nabor::knn

body_exprs <- as.list(exprs[[which(is_loop)]][[4]])[-1]

log_row <- function(step, label, secs, mem_mb) {
  row <- data.frame(step = step, label = label, secs = round(secs, 3), r_heap_mb = mem_mb)
  write.table(row, results_csv, sep = ",", row.names = FALSE, qmethod = "double",
              col.names = !file.exists(results_csv), append = file.exists(results_csv))
}
if (file.exists(results_csv)) file.remove(results_csv)

assign("file", files[1], envir = globalenv())
for (i in seq_along(body_exprs)) {
  label <- substr(paste(deparse(body_exprs[[i]], width.cutoff = 100L)[1], collapse = ""), 1, 80)
  gc(reset = TRUE, verbose = FALSE)
  t0 <- Sys.time()
  eval(body_exprs[[i]], envir = globalenv())
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  peak <- sum(gc(verbose = FALSE)[, 6])
  log_row(i, label, secs, round(peak))
}
cat("done\n")
