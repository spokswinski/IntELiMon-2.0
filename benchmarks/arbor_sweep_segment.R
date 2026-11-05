# Runs arbor to tree instances once per parameter setting on one scan, saving each setting's labelled points. Each setting
# changes one value from arbor's defaults. Steps that no setting changes run once.
#
# Usage: Rscript benchmarks/arbor_sweep_segment.R <input.las> <output_dir>

suppressMessages({library(lidR); library(arbor); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
base <- arbor_parameters_default
change <- function(...) { p <- base; for (f in list(...)) p <- f(p); p }

settings <- list(
  default = base,
  seed_passage_8 = change(function(p) { p$seed$min_passage <- 8L; p }),
  seed_passage_30 = change(function(p) { p$seed$min_passage <- 30L; p }),
  max_gap_0_5 = change(function(p) { p$path_finder$max_gap <- 0.5; p }),
  max_gap_2 = change(function(p) { p$path_finder$max_gap <- 2; p }),
  seed_slice_1_3 = change(function(p) { p$seed$slice_at <- c(1.1, 1.3); p }),
  wood_k_40 = change(function(p) { p$woodlikelihood$k <- 40L; p }),
  high_wood_0_8 = change(function(p) { p$semantic$high_pwood_threshold <- 0.8; p }),
  no_oversegmentation_solver = change(function(p) { p$instance$oversegmentation_solver_enabled <- FALSE; p }),
  # Second round: the opposite direction, wider steps, and two semantic parameters not yet moved
  wood_k_120 = change(function(p) { p$woodlikelihood$k <- 120L; p }),
  wood_k_160 = change(function(p) { p$woodlikelihood$k <- 160L; p }),
  high_wood_0_95 = change(function(p) { p$semantic$high_pwood_threshold <- 0.95; p }),
  seed_slice_0_5 = change(function(p) { p$seed$slice_at <- c(0.5, 0.7); p }),
  seed_passage_60 = change(function(p) { p$seed$min_passage <- 60L; p }),
  max_gap_4 = change(function(p) { p$path_finder$max_gap <- 4; p }),
  medium_wood_0_6 = change(function(p) { p$semantic$medium_pwood_threshold <- 0.6; p }),
  medium_wood_0_85 = change(function(p) { p$semantic$medium_pwood_threshold <- 0.85; p }),
  wood_cluster_500 = change(function(p) { p$semantic$connected_components_min <- 500L; p }),
  wood_cluster_5000 = change(function(p) { p$semantic$connected_components_min <- 5000L; p })
)

prepared <- segment_ground(hybrid_homogeneization(readTLSLAS(args[1], select = "xyz")), base)
for (name in names(settings)) {
  path <- file.path(args[2], paste0(name, ".rds"))
  if (file.exists(path)) next
  params <- settings[[name]]
  t0 <- Sys.time()
  result <- tryCatch({
    las <- segment_semantic(wood_likelihood(prepared, params), params)
    las <- segment_instance(las, find_seeds(las, params), params)
    list(points = las@data[, .(X, Y, Z, hag, treeID, foliage)], secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  }, error = function(e) { cat("ERROR", name, conditionMessage(e), "\n"); NULL })
  if (is.null(result)) next
  saveRDS(result, path)
  cat(sprintf("%-28s %5d instances %6.1f s\n", name, uniqueN(result$points[treeID > 0]$treeID), result$secs))
  rm(result); invisible(gc())
}
