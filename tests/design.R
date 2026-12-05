library(scDist)

set.seed(81)
meta <- data.frame(condition = rep(0:1, each = 50),
                   patient = factor(rep(1:10, each = 10)),
                   age = rnorm(100), cluster = "A")
counts <- matrix(rnorm(40 * 100), 40, 100)
counts[1:5, ] <- counts[1:5, ] + rep(meta$condition * 3, each = 5)
rownames(counts) <- paste0("g", 1:40)
run <- function(...) {
  set.seed(17)
  scDist(counts, meta, clusters = "cluster", d = 3, ...)
}
for (method in c("EB_fdr", "EB_shrink", "debias")) {
  for (mixed in c(FALSE, TRUE)) {
    legacy <- run(fixed.effects = c("condition", "age"),
                  random.effects = if (mixed) "patient" else character(), method = method)
    custom <- run(design = if (mixed) ~ condition + age + (1 | patient) else
                    y ~ condition + age, method = method)
    stopifnot(identical(legacy$results, custom$results),
              identical(legacy$vals$A$beta, custom$vals$A$beta),
              custom$vals$A$coefficient == "condition")
  }
}

# Compare transformed, interacting and no-intercept formulas to direct lm fits.
# Keeping the formula's original environment permits user-defined transforms.
local({
  shift <- 0.5
  transform_age <- function(x) (x - shift)^2
  for (f in list(~ condition * age + I(age^2),
                 ~ 0 + condition + age, ~ transform_age(age) + condition)) {
    out <- run(design = f, method = "EB_shrink")
    vals <- out$vals$A
    expected <- vapply(seq_len(3), function(k) {
      data <- vals$data
      data$y <- vals$scores[, k]
      summary(lm(out$design, data))$coefficients[vals$coefficient, 1]
    }, numeric(1))
    stopifnot(isTRUE(all.equal(vals$beta, expected)),
              identical(out$design[[2]], as.name("y")))
  }
})

# Multi-level factor: first contrast, not the next numeric predictor or intercept.
meta$group <- factor(rep(c("a", "b", "c", "a"), each = 25))
multi <- run(design = ~ group + age, method = "EB_shrink")
stopifnot(multi$vals$A$coefficient == "groupb")

# Random slopes are detected from the formula, independently of random.effects.
slope <- run(design = ~ condition + age + (1 + age | patient), method = "EB_shrink")
v <- slope$vals$A
direct <- lmerTest::lmer(slope$design, v$data,
  control = lme4::lmerControl(check.conv.singular = "ignore"))
stopifnot(isTRUE(all.equal(tail(v$beta, 1),
                          unname(summary(direct)$coefficients["condition", 1]))))

# Gene-level follow-up uses the selected coefficient, including without an intercept.
no_intercept <- run(design = ~ 0 + condition + age, method = "EB_shrink")
meta$cell_type <- meta$cluster
invisible(capture.output(fi <- featureImportance(counts, meta, no_intercept, "A", 1)))
gene_data <- no_intercept$vals$A$data
gene_data$y <- counts[1, ]
gene_fit <- summary(lm(no_intercept$design, gene_data))$coefficients
stopifnot(abs(fi$pval[1] - gene_fit["condition", 4]) < 1e-12)

expect_error <- function(expr, pattern) {
  error <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}
expect_error(run(design = ~ condition, fixed.effects = "condition"), "either")
expect_error(run(design = ~ condition, random.effects = "patient"), "either")
expect_error(run(design = "~ condition"), "formula")
expect_error(run(design = response ~ condition), "response")
expect_error(run(design = ~ missing_column), "missing_column")
expect_error(run(design = ~ .), "explicit predictor")
expect_error(run(design = ~ 1), "non-intercept")
meta$duplicate <- meta$condition
expect_error(run(design = ~ condition + duplicate), "rank deficient")
meta$age[1] <- NA
expect_error(run(design = ~ condition + age), "complete")
