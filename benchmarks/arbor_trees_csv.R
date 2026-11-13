# Writes the inventory that arbor_export.R saved for each scan to CSV, with whether arbor measured the DBH directly.
#
# Usage: Rscript benchmarks/arbor_trees_csv.R <run_dir>

run_dir <- commandArgs(trailingOnly = TRUE)[1]
for (dir in list.dirs(run_dir, recursive = FALSE)) {
  for (name in c("arbor", "arbor_patched")) {
    path <- file.path(dir, paste0(name, ".rds"))
    if (!file.exists(path)) next
    saved <- readRDS(path)
    trees <- merge(as.data.frame(saved$trees)[, c("treeID", "dbh", "x", "y")],
                   as.data.frame(saved$stats)[, c("treeID", "H", "note")], by = "treeID")
    trees$direct <- is.na(trees$note) | trees$note == ""
    out <- if (name == "arbor") "arbor_stock.csv" else "arbor_patched.csv"
    utils::write.csv(trees, file.path(dir, out), row.names = FALSE)
    cat(basename(dir), name, nrow(trees), "trees;", paste(names(table(saved$stats$note)), table(saved$stats$note),
                                                          collapse = "; "), "\n")
  }
}
