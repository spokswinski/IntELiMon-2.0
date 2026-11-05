# Leave-one-out skill of the production lm models, from the fits saved with them. This needs no refitting:
# the leave-one-out residual is the residual divided by (1 - leverage). It only covers holding out single
# plots, so skill at new sites will be no higher, and predictors chosen on the same data make it optimistic.
#
# Usage: Rscript benchmarks/model_skill.R <models_dir> <out.csv>

args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], pattern = "\\.rda$", recursive = TRUE, full.names = TRUE)
rows <- lapply(files, function(path) {
  m <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!inherits(m, "lm")) return(NULL)
  y <- stats::model.response(stats::model.frame(m))
  h <- stats::hatvalues(m)
  press <- sum((stats::residuals(m) / (1 - h))^2)
  total <- sum((y - mean(y))^2)
  loo_median_ape <- stats::median(abs(stats::residuals(m) / (1 - h)) / pmax(abs(y), 1e-9))
  data.frame(model = sub("\\.rda$", "", basename(path)), n = length(y), predictors = length(stats::coef(m)) - 1L,
             r2 = summary(m)$r.squared, adj_r2 = summary(m)$adj.r.squared, loo_r2 = 1 - press / total,
             max_leverage = max(h), y_zero_share = mean(y == 0), loo_median_ape = loo_median_ape)
})
out <- do.call(rbind, rows)
utils::write.csv(out, args[2], row.names = FALSE)
cat(nrow(out), "models\n")
print(round(sapply(out[, c("r2", "adj_r2", "loo_r2")], stats::quantile, c(0.1, 0.25, 0.5, 0.75, 0.9)), 3))
cat("loo_r2 under 0:", sum(out$loo_r2 < 0), " under 0.5:", sum(out$loo_r2 < 0.5), " at least 0.7:", sum(out$loo_r2 >= 0.7), "\n")
cat("predictors per plot, median:", round(stats::median(out$predictors / out$n), 3), "\n")
