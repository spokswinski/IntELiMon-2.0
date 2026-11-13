# Every term of the 123 production site models with the scales needed to turn a change in a metric into a change in a prediction:
# coefficient, the predictor's training median and standard deviation, and the model's residual standard deviation and response
# spread. Extends benchmarks/model_dependencies.R, which lists the predictors only.
#
# Usage: Rscript benchmarks/model_terms.R <models_dir> <output.csv>

args <- commandArgs(trailingOnly = TRUE)
files <- sort(list.files(args[1], "[.]rda$", full.names = TRUE))
rows <- lapply(files, function(f) {
  m <- readRDS(f)
  s <- summary(m)
  co <- s$coefficients
  mf <- m$model
  terms <- setdiff(rownames(co), "(Intercept)")
  num <- function(p) if (p %in% names(mf) && is.numeric(mf[[p]])) mf[[p]] else rep(NA_real_, nrow(mf))
  data.frame(
    model = sub("[.]rda$", "", basename(f)), response = names(mf)[1], n = nrow(mf), r2 = s$r.squared, resid_sd = s$sigma,
    y_median = stats::median(mf[[1]]), y_sd = stats::sd(mf[[1]]), term = terms, coefficient = unname(co[terms, 1]),
    p_value = unname(co[terms, 4]), x_median = vapply(terms, function(p) stats::median(num(p)), numeric(1)),
    x_sd = vapply(terms, function(p) stats::sd(num(p)), numeric(1)), row.names = NULL
  )
})
d <- do.call(rbind, rows)
utils::write.csv(d, args[2], row.names = FALSE)
cat(length(files), "models,", nrow(d), "terms;", sum(is.na(d$x_sd)), "terms without a plain numeric column\n")
print(d$term[is.na(d$x_sd)])
