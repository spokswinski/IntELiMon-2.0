# Per-statement time and memory of a production IntELiMon script (1.2.1 layout: one block holding the setup, the functions and
# the per-file loop) on one scan. The script is parsed, not edited: everything outside the loop runs as written with the scan and
# output folder as its arguments, then each top-level statement of the loop body runs under a timer.
#
# Memory per statement: the R heap high-water mark (gc "max used", which misses C/C++ allocations) and the process peak working
# set after the statement, read from Windows, which shows the statement that raised the process peak.
#
# Usage: Rscript benchmarks/profile_production.R <script.R> <scan.ptx> <out_dir> <results.csv>

args <- commandArgs(trailingOnly = TRUE)
script <- args[1]; scan <- normalizePath(args[2], winslash = "/"); out_dir <- args[3]; results_csv <- args[4]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- normalizePath(out_dir, winslash = "/")
results_csv <- file.path(normalizePath(dirname(results_csv), winslash = "/"), basename(results_csv))
if (file.exists(results_csv)) file.remove(results_csv)

memory_mb <- function() {
  cmd <- sprintf("$p = Get-Process -Id %d; \"$($p.PeakWorkingSet64) $($p.WorkingSet64)\"", Sys.getpid())
  v <- suppressWarnings(as.numeric(strsplit(system2("powershell", c("-NoProfile", "-Command", shQuote(cmd)), stdout = TRUE),
                                            " ")[[1]]))
  round(v / 2^20)
}

exprs <- parse(script, keep.source = TRUE)
# Top-level blocks are opened into their statements, so the per-file loop is found whether or not it sits inside one
statements <- unlist(lapply(exprs, function(e) if (is.call(e) && identical(e[[1]], as.name("{"))) as.list(e)[-1] else list(e)),
                     recursive = FALSE)
is_loop <- vapply(statements, function(e) is.call(e) && identical(e[[1]], as.name("for")), logical(1))

# The script reads its input and output from commandArgs(trailingOnly = TRUE)
script_args <- c(scan, out_dir)
commandArgs <- function(trailingOnly = FALSE) if (trailingOnly) script_args else base::commandArgs(FALSE)
for (s in statements[!is_loop]) eval(s, envir = globalenv())
loop <- statements[[which(is_loop)[1]]]
assign(as.character(loop[[2]]), basename(scan), envir = globalenv())
body <- as.list(loop[[4]])[-1]

label_of <- function(e) gsub("\\s+", " ", substr(paste(deparse(e, width.cutoff = 200L)[1], collapse = " "), 1, 110))
for (i in seq_along(body)) {
  invisible(gc(reset = TRUE)); before <- sum(gc()[, 2])
  t0 <- Sys.time()
  eval(body[[i]], envir = globalenv())
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  heap <- round(sum(gc()[, 6]) - before)
  mem <- memory_mb()
  row <- data.frame(step = i, label = label_of(body[[i]]), secs = round(secs, 3), r_heap_peak_mb = heap, process_peak_mb = mem[1],
                    process_now_mb = mem[2])
  write.table(row, results_csv, sep = ",", row.names = FALSE, qmethod = "double", col.names = !file.exists(results_csv),
              append = file.exists(results_csv))
}
cat("done\n")
