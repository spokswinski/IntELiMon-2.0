# Tests whether the production models predict held-out plots better with no new metrics. Each plot is held out
# in turn, and the method is applied to the remaining plots, including any selection or tuning. Predictions are
# floored at 0, as RunModel.R does.
#   current   the production predictors, refitted
#   backward  backward elimination from those predictors by BIC
#   ridge     those predictors with ridge shrinkage, tuned by generalized cross-validation
# All methods start from predictors chosen with every plot included, so their absolute skill is optimistic,
# and the comparison between them is the useful part.
#
# Usage: Rscript benchmarks/model_simplify.R <models_dir> <out.csv>

args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], pattern = "\\.rda$", recursive = TRUE, full.names = TRUE)

fit_ls <- function(X, y) {
  beta <- stats::lm.fit(cbind(1, X), y)$coefficients
  beta[is.na(beta)] <- 0
  beta
}

backward <- function(X, y) {
  keep <- seq_len(ncol(X))
  bic <- function(k) {
    res <- y - cbind(1, X[, k, drop = FALSE]) %*% fit_ls(X[, k, drop = FALSE], y)
    length(y) * log(max(sum(res^2), 1e-12) / length(y)) + (length(k) + 1) * log(length(y))
  }
  best <- bic(keep)
  while (length(keep) > 1L) {
    scores <- vapply(seq_along(keep), function(i) bic(keep[-i]), 0)
    if (min(scores) >= best) break
    best <- min(scores)
    keep <- keep[-which.min(scores)]
  }
  beta <- numeric(ncol(X) + 1L)
  beta[c(1L, keep + 1L)] <- fit_ls(X[, keep, drop = FALSE], y)
  beta
}

ridge <- function(X, y) {
  centre <- colMeans(X)
  scale <- apply(X, 2, stats::sd)
  scale[scale == 0] <- 1
  Z <- sweep(sweep(X, 2, centre), 2, scale, "/")
  s <- svd(Z)
  uty <- crossprod(s$u, y - mean(y))
  gcv <- vapply(10^seq(-3, 3, by = 0.25), function(lambda) {
    shrink <- s$d^2 / (s$d^2 + lambda)
    res <- sum((y - mean(y))^2) - sum(uty^2) + sum(((1 - shrink) * uty)^2)
    res / max(length(y) - 1 - sum(shrink), 1)^2
  }, 0)
  lambda <- 10^seq(-3, 3, by = 0.25)[which.min(gcv)]
  b <- s$v %*% (s$d / (s$d^2 + lambda) * uty) / scale
  c(mean(y) - sum(b * centre), b)
}

rows <- lapply(files, function(path) {
  m <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!inherits(m, "lm")) return(NULL)
  y <- stats::model.response(stats::model.frame(m))
  X <- stats::model.matrix(m)[, -1L, drop = FALSE]
  n <- length(y)
  methods <- list(current = fit_ls, backward = backward, ridge = ridge)
  skill <- vapply(methods, function(method) {
    predicted <- vapply(seq_len(n), function(i) {
      beta <- method(X[-i, , drop = FALSE], y[-i])
      max(sum(c(1, X[i, ]) * beta), 0)
    }, 0)
    1 - sum((y - predicted)^2) / sum((y - mean(y))^2)
  }, 0)
  sizes <- sum(backward(X, y)[-1L] != 0)
  data.frame(model = sub("\\.rda$", "", basename(path)), n = n, predictors = ncol(X), backward_predictors = sizes,
             t(skill))
})
out <- do.call(rbind, rows)
utils::write.csv(out, args[2], row.names = FALSE)
s <- out[, c("current", "backward", "ridge")]
print(round(sapply(s, stats::quantile, c(0.1, 0.25, 0.5, 0.75, 0.9)), 3))
print(rbind(under_0 = colSums(s < 0), under_0.5 = colSums(s < 0.5), at_least_0.7 = colSums(s >= 0.7)))
best <- pmax(out$backward, out$ridge)
cat("better than current: backward", sum(out$backward > out$current), " ridge", sum(out$ridge > out$current), "of", nrow(out),
    "\n")
cat("median change: backward", round(stats::median(out$backward - out$current), 3), " ridge",
    round(stats::median(out$ridge - out$current), 3), "\n")
cat("predictors: current median", stats::median(out$predictors), " backward median", stats::median(out$backward_predictors), "\n")
