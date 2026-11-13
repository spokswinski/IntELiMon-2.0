# Runs arbor on one clipped IntELiMon LAS file: default parameters twice, then a small sweep.
# Writes stage timings, tree counts and DBH for each run. Exploratory only.
#
# Usage: Rscript benchmarks/arbor_test.R <input.las> <output_dir> [threads]

suppressMessages({library(lidR); library(arbor)})
args <- commandArgs(trailingOnly = TRUE)
input <- args[1]
out_dir <- args[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (length(args) > 2) lidR::set_lidr_threads(as.integer(args[3]))

timed <- function(store, name, expr) {
  t0 <- Sys.time()
  value <- force(expr)
  store[[name]] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  cat(sprintf("  %-22s %8.1f s\n", name, store[[name]]))
  value
}

# Stages that do not depend on the tuned parameters run once per wood_likelihood setting
prepare <- function(params, times) {
  las <- timed(times, "read", readTLSLAS(input, select = "xyz"))
  cat("  points read:", npoints(las), "\n")
  las <- timed(times, "homogenize", hybrid_homogeneization(las))
  cat("  after homogenize:", npoints(las), "\n")
  las <- timed(times, "ground", segment_ground(las, params))
  timed(times, "wood_likelihood", wood_likelihood(las, params))
}

run_variant <- function(las, params, id, times) {
  las <- timed(times, "semantic", segment_semantic(las, params))
  see <- timed(times, "seeds", find_seeds(las, params))
  las <- timed(times, "instance", segment_instance(las, see, params))
  n_seed <- length(unique(see$treeID))
  ids <- setdiff(unique(las$treeID), 0L)
  trees <- las@data[treeID > 0, .(n = .N, h = max(hag)), by = treeID]
  q <- timed(times, "qsf", tryCatch(qsf(filter_poi(las, treeID > 0), min_height = 2, params = params),
                                    error = function(e) {cat("  qsf error:", conditionMessage(e), "\n"); NULL}))
  dbh <- if (!is.null(q)) tryCatch(as.data.frame(qsm_dbh(q)), error = function(e) NULL) else NULL
  if (!is.null(dbh)) dbh$variant <- id
  trees$variant <- id
  list(summary = data.frame(variant = id, seeds = n_seed, trees = length(ids),
                            trees_over_2m = sum(trees$h > 2), dbh_measured = if (is.null(dbh)) NA else nrow(dbh)),
       trees = trees, dbh = dbh)
}

default <- arbor_parameters_default
variants <- list(
  default_1 = default,
  default_2 = default,
  min_passage_8 = local({p <- default; p$seed$min_passage <- 8; p}),
  min_passage_30 = local({p <- default; p$seed$min_passage <- 30; p}),
  max_gap_0_5 = local({p <- default; p$path_finder$max_gap <- 0.5; p}),
  max_gap_2 = local({p <- default; p$path_finder$max_gap <- 2; p}),
  k_30 = local({p <- default; p$path_finder$k_neighborhood_connectivity <- 30; p}),
  cut_0_5 = local({p <- default; p$global$cut_above_ground <- 0.5; p}),
  slice_1_3 = local({p <- default; p$seed$slice_at <- c(1.1, 1.3); p})
)

results <- list()
base <- NULL
for (id in names(variants)) {
  cat("==", id, "\n")
  times <- new.env()
  if (is.null(base) || id == "default_2") base <- prepare(variants[[id]], times)
  r <- tryCatch(run_variant(base, variants[[id]], id, times),
                error = function(e) {cat("  FAILED:", conditionMessage(e), "\n"); NULL})
  if (is.null(r)) next
  r$summary$secs <- sum(unlist(as.list(times)))
  print(r$summary)
  results[[id]] <- r
  write.csv(do.call(rbind, lapply(results, `[[`, "summary")), file.path(out_dir, "summary.csv"), row.names = FALSE)
  write.csv(data.table::rbindlist(lapply(results, `[[`, "dbh"), fill = TRUE), file.path(out_dir, "dbh.csv"), row.names = FALSE)
  write.csv(data.table::rbindlist(lapply(results, `[[`, "trees"), fill = TRUE), file.path(out_dir, "trees.csv"),
            row.names = FALSE)
  times_df <- data.frame(variant = id, stage = ls(times), secs = unlist(mget(ls(times), envir = times)))
  write.table(times_df, file.path(out_dir, "times.csv"), sep = ",", row.names = FALSE,
              col.names = !file.exists(file.path(out_dir, "times.csv")), append = TRUE)
}
cat("done\n")
