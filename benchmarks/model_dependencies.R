# Lists every predictor of the site models and flags those in metric families that 2.0 changes.
#
# Usage: Rscript benchmarks/model_dependencies.R <models_dir> <output.csv> <output.md>

args <- commandArgs(trailingOnly = TRUE)
models_dir <- args[1]
out_csv <- args[2]
out_md <- args[3]

family_of <- function(v) {
  if (grepl("_prop_(mn|sd|sk|ku)$", v)) return("prop")
  if (v %in% c("GCvol", "USvol", "MSvol", "OSvol")) return("volume")
  if (v %in% c("LAI", "ULAI", "MLAI", "OLAI", "FHD", "GiSimp")) return("lai")
  if (v %in% c("TBA", "Basalarea", "TreesN", "MDBH", "StemsPacre", "MeanTH", "MaxTH", "SDHT")) return("tree")
  ""
}

files <- sort(list.files(models_dir, pattern = "\\.rda$", full.names = TRUE))
rows <- list()
models <- list()
for (f in files) {
  m <- readRDS(f)
  name <- sub("\\.rda$", "", basename(f))
  s <- summary(m)
  co <- s$coefficients
  mf <- m$model
  predictors <- setdiff(rownames(co), "(Intercept)")
  fam <- vapply(predictors, family_of, character(1))
  rows[[name]] <- data.frame(
    model = name,
    site = sub(".*_", "", name),
    response = names(mf)[1],
    n = nrow(mf),
    r_squared = round(s$r.squared, 3),
    predictor = predictors,
    family = fam,
    coefficient = signif(co[predictors, 1], 4),
    p_value = signif(co[predictors, 4], 3),
    train_median = vapply(predictors, function(p) {
      if (p %in% names(mf) && is.numeric(mf[[p]])) signif(median(mf[[p]]), 4) else NA_real_
    }, numeric(1)),
    row.names = NULL
  )
  models[[name]] <- rows[[name]]
}
long <- do.call(rbind, rows)
write.csv(long, out_csv, row.names = FALSE)

line <- function(d) {
  vars <- ifelse(d$family != "", sprintf("**%s**", d$predictor), d$predictor)
  fams <- sort(unique(d$family[d$family != ""]))
  sprintf("| %s | %s | %d | %.2f | %s | %s |", d$model[1], d$site[1], d$n[1], d$r_squared[1],
          if (length(fams)) paste(fams, collapse = ", ") else "none", paste(vars, collapse = ", "))
}
hdr <- c("| Model | Site | Training n | R² | Affected families | Predictors (affected in bold) |",
         "|---|---|---:|---:|---|---|")
affected <- Filter(function(d) any(d$family != ""), models)
clean <- Filter(function(d) all(d$family == ""), models)

md <- c("# Site models affected by 2.0 metric changes", "",
        sprintf(paste("%d of %d production models use at least one affected metric.",
                      "Source: `additional_models` in `fws-lidar-development (3).zip`."), length(affected), length(models)), "",
        "## Models by family", "")
for (fam in c("prop", "volume", "lai", "tree")) {
  hit <- Filter(function(d) fam %in% d$family, models)
  md <- c(md, sprintf("- **%s** (%d models): %s", fam, length(hit), paste(names(hit), collapse = ", ")))
}
md <- c(md, "", "## Affected models", "", hdr, vapply(affected, line, character(1)), "",
        "## Models with no affected metrics", "", hdr, vapply(clean, line, character(1)), "",
        "## Training values of affected predictors", "",
        "| Predictor | Family | Models | Median of training medians |", "|---|---|---:|---:|")
aff <- long[long$family != "", ]
for (p in sort(unique(aff$predictor))) {
  a <- aff[aff$predictor == p, ]
  md <- c(md, sprintf("| %s | %s | %d | %s |", p, a$family[1], nrow(a), format(median(a$train_median, na.rm = TRUE), digits = 4)))
}
writeLines(md, out_md, useBytes = FALSE)

cat("models", length(models), "affected", length(affected), "clean", length(clean), "\n")
for (fam in c("prop", "volume", "lai", "tree")) {
  cat(fam, sum(vapply(models, function(d) fam %in% d$family, logical(1))), "\n")
}
simple_terms <- unlist(lapply(files, function(f) names(readRDS(f)$model)))
cat("non-simple terms:", paste(unique(long$predictor[!long$predictor %in% simple_terms]), collapse = "; "), "\n")
print(aggregate(train_median ~ predictor, aff[aff$family == "volume", ], function(x) signif(range(x), 3)))
