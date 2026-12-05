library(scDist)

pcDiff <- getFromNamespace("pcDiff", "scDist")
debiasDistance <- getFromNamespace("debiasDistance", "scDist")

# Analytic Wald example and boundary cases, independent of fitted model code.
z <- debiasDistance(c(3, 4), c(0.5, 0.5))
stopifnot(abs(z$squared - 24.5) < 1e-12,
          abs(z$variance - 24.75) < 1e-12,
          isTRUE(all.equal(c(z$lower, z$upper),
                          sqrt(24.5 + c(-1, 1) * qnorm(0.975) * sqrt(24.75)))))
stopifnot(debiasDistance(0, 1)$variance == 2,
          debiasDistance(0, 1)$lower == 0,
          is.na(debiasDistance(1, 0)$lower),
          debiasDistance(0.8, 1)$lower == 0,
          is.na(debiasDistance(rep(0, 8), rep(1, 8))$upper))
# Only the effect-squared term is truncated; the 2*s^4 contribution remains.
mixed_variance <- debiasDistance(c(0, 2), c(1, 1))$variance
stopifnot(mixed_variance == 16)

# Fixed scores make it possible to compare EB output directly to ASH, including
# the random draws, without a second PCA or a mixed-model approximation.
set.seed(15)
metadata <- data.frame(condition = rep(0:1, each = 40),
                       donor = factor(rep(1:10, each = 8)), cluster = "A")
X <- matrix(rnorm(80 * 40), 80, 40)
X[, 1:5] <- X[, 1:5] + metadata$condition * 2
pca <- prcomp(X, rank. = 3)
run_pc <- function(method, truncate = FALSE, RE = FALSE) {
  pcDiff(pca, metadata, if (RE) y ~ condition + (1 | donor) else y ~ condition,
         y ~ 1, d = 3, RE = RE, truncate = truncate, method = method)
}
for (method in c("EB_fdr", "EB_shrink")) {
  set.seed(42)
  fit <- run_pc(method)
  set.seed(42)
  a <- if (method == "EB_fdr") {
    ashr::ash(fit$beta, fit$beta_sd)
  } else ashr::ash(fit$beta, fit$beta_sd, method = "shrink")
  distances <- sqrt(rowSums(ashr::get_post_sample(a, 10000)^2))
  stopifnot(identical(fit$D.est, median(distances)),
            identical(fit$D.lb, quantile(distances, .025)),
            identical(fit$D.ub, quantile(distances, .975)))
}

# The debiased method must not create posterior fields or use the old D.se.
debiased <- run_pc("debias")
v <- sum(4 * pmax(debiased$beta^2 - debiased$beta_sd^2, 0) *
           debiased$beta_sd^2 + 2 * debiased$beta_sd^4)
q <- sum(debiased$beta^2 - debiased$beta_sd^2)
stopifnot(v > 0, is.na(debiased$D.post.med),
          isTRUE(all.equal(debiased$D.se, sqrt(v))),
          isTRUE(all.equal(debiased$D.est, sqrt(max(q, 0)))),
          isTRUE(all.equal(debiased$D.lb, sqrt(max(q - qnorm(.975) * sqrt(v), 0)))))
mixed <- run_pc("debias", RE = TRUE)
stopifnot(is.finite(mixed$D.est), mixed$method == "debias")

# A near-null fit can still give an empty interval despite positive variance.
# Repeated scores exercise this boundary deterministically; they are not an
# independence simulation. Truncating D.hat must not fabricate a [0, 0] interval.
null_pca <- list(x = matrix(rep(c(-1, 1), 160), ncol = 8), sdev = rep(1, 8))
null_data <- data.frame(condition = rep(0:1, each = 20))
null_fit <- function(truncate) {
  caught <- character()
  value <- withCallingHandlers(
    pcDiff(null_pca, null_data, y ~ condition, y ~ 1, 8, FALSE, truncate, "debias"),
    warning = function(w) {caught <<- c(caught, conditionMessage(w));
                           invokeRestart("muffleWarning")})
  stopifnot(any(grepl("Wald interval unavailable", caught)))
  value
}
raw <- null_fit(FALSE)
truncated <- null_fit(TRUE)
stopifnot(raw$D.hat < 0, truncated$D.hat == 0,
          identical(raw$D.hat.raw, truncated$D.hat.raw),
          raw$D.est == 0, is.na(raw$D.lb), is.na(raw$D.ub), raw$D.se > 0)

# Public API: default compatibility, method dispatch and plot consumption.
counts <- t(X)
rownames(counts) <- paste0("gene", seq_len(nrow(counts)))
run <- function(method = NULL) {
  set.seed(19)
  args <- list(counts, metadata, "condition", clusters = "cluster", d = 3)
  if (!is.null(method)) args$method <- method
  do.call(scDist, args)
}
default <- run()
explicit <- run("EB_fdr")
# Formula environments differ between calls; compare the returned statistics.
stopifnot(identical(default$results, explicit$results),
          identical(default$vals, explicit$vals), default$method == "EB_fdr")
for (method in c("EB_fdr", "EB_shrink", "debias")) {
  fit <- run(method)
  vals <- fit$vals$A
  stopifnot(fit$method == method, vals$method == method,
            identical(unname(unlist(fit$results[1, 1:3])),
                      unname(c(vals$D.est, vals$D.lb, vals$D.ub))),
            identical(vals$beta, default$vals$A$beta),
            identical(vals$W, default$vals$A$W),
            identical(vals$dfs, default$vals$A$dfs))
  plotted <- ggplot2::ggplot_build(DistPlot(fit))
  stopifnot(isTRUE(all.equal(plotted$data[[1]]$ymin, unname(vals$D.lb))),
            isTRUE(all.equal(plotted$data[[1]]$ymax, unname(vals$D.ub))))
}
invalid <- try(scDist(NULL, NULL, "condition", clusters = "cluster",
                      method = "unknown"), silent = TRUE)
stopifnot(inherits(invalid, "try-error"))
