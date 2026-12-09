# arbor's own trees as Inventory/<scan>_inv.csv files that pipeline_field_score.py reads: position, height and arbor's QSM diameter
# (allometry where it has no measurement), with no TreeLS fit and no combining. A tree of 10 cm or more is a "tree".
#
# Usage: Rscript benchmarks/arbor_only_inventory.R <folder of scan LAS files (*_2.las)> <out dir>
library(IntELiMon)
args <- commandArgs(trailingOnly = TRUE)
out <- file.path(args[2], "Inventory")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
files <- list.files(args[1], pattern = "_2[.]las$", full.names = TRUE)
files <- files[!grepl("stems", files)]
for (f in files) {
  s <- sub("[.]las$", "", basename(f))
  t0 <- Sys.time()
  t <- as.data.frame(tls_arbor_trees(f)$trees)
  inv <- data.frame(TreeID = t$treeID, X = t$x, Y = t$y, H = t$H, DBH = t$dbh_cm / 2.54,
                    Class = ifelse(t$dbh_cm >= 10, "tree", "sapling"), Source = "arbor")
  write.csv(inv, file.path(out, paste0(s, "_inv.csv")), row.names = FALSE)
  cat(s, nrow(inv), "trees,", sum(inv$Class == "tree", na.rm = TRUE), "of 10 cm or more,",
      round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "s\n")
}
