
#' @export
#'
#' @title scDist: Identify perturbed cell types in
#' single-cell RNA-seq data
#'
#' @description Estimate the distance between
#' condition means in gene expression space.
#'
#' @param normalized_counts A matrix containing
#' normalized data with genes on rows and cells
#' on columns
#' @param meta.data A data frame containing meta data for each cell.
#' @param fixed.effects The columns in meta.data corresponding to the fixed effects. In
#' a typical case, this would be the condition of interest. May be omitted when
#' \code{design} is supplied.
#' @param random.effects The columns in meta.data corresponding to the random effects.
#' In a typical use case this would be the column containing patient ID.
#' @param clusters The column containing the cell-type annotation.
#' @param d The number of PCs to use.
#' @param truncate Whether to truncate the stored squared-distance estimate
#' \code{vals[[cluster]]$D.hat} at zero. The reported \code{debias} distance
#' always truncates at zero, and its interval uses the untruncated estimate.
#' @param min.count.per.cell The minimum number of cells per cluster to perform the estimation.
#' @param weights An optional vector of length equal to the number of genes specifying the weight
#' to place on each gene in the distance estimate.
#' @param method Distance estimator: \code{"EB_fdr"} (default) uses the original
#' ASH settings; \code{"EB_shrink"} uses \code{ashr::ash(method = "shrink")};
#' \code{"debias"} uses the square root of the nonnegative, variance-corrected
#' squared-distance estimate and an approximate 95\% Wald interval.
#' @param design Optional model formula, such as
#' \code{~ condition + age + (1 | patient)} or
#' \code{y ~ condition * age + (1 + age | patient)}. The response must be
#' \code{y} (the current PC score) or omitted. All predictor variables must be
#' columns in \code{meta.data}; transformations and interactions are supported.
#' Specify either \code{design} or \code{fixed.effects}/\code{random.effects}.
#' Formulas using \code{.} are not supported.
#'
#' @details The EB methods report equal-tailed posterior credible intervals.
#' The \code{debias} method constructs a Wald interval on the squared-distance
#' scale, intersects it with the nonnegative range, and takes square roots of
#' the endpoints. It assumes independent Gaussian coefficient estimates with
#' known standard errors and a fixed projection. Coverage is approximate when
#' PCs and standard errors are estimated, particularly near zero. Its variance
#' estimate is \eqn{\sum_k [4\max(\hat{\theta}_k^2-s_k^2,0)s_k^2+2s_k^4]},
#' which is nonnegative. Zero or nonfinite variance estimates or empty
#' intersections produce \code{NA} interval bounds
#' and a warning. The hypothesis-test procedure is the same for all methods.
#' For either formula interface, the distance and test concern the first
#' non-intercept coefficient in the fixed-effects model matrix, not an omnibus
#' comparison of all coefficients. For a multi-level factor this is its first
#' contrast; with interactions, main effects are conditional on the other
#' predictors being zero or at their reference levels. Models must have an
#' estimable non-intercept coefficient and a full-rank fixed-effects design.
#' Custom designs require complete predictor data.
#'
#' @return A list with components
#' \itemize{
#' \item \code{results} - A data frame containing the cell
#' type, estimated distance, and other statistics such as p-value.
#' \item \code{vals} For each cell type a list of more detailed
#' information (such as raw data) and coefficients for each PC are
#' included.
#' \item \code{method} - The selected distance estimator. In each entry of
#' \code{vals}, \code{D.est}, \code{D.lb}, and \code{D.ub} contain its estimate
#' and interval; \code{D.interval.status} describes the interval. Posterior fields
#' \code{D.post.med}, \code{D.post.lb}, and \code{D.post.ub} are \code{NA} for
#' \code{debias}. \code{D.hat.raw} is the untruncated squared estimate, and
#' \code{D.var} and \code{D.se} describe its approximate variance and standard error.
#' \item \code{design} - The model formula with response \code{y}. Each entry of
#' \code{vals} includes \code{coefficient}, the fixed-effect coefficient used.
#' }
#'
#' @importFrom irlba prcomp_irlba
#' @importFrom lmerTest lmer
#' @importFrom lme4 lmerControl
#' @importFrom ashr ash get_post_sample
#' @importFrom stats as.formula complete.cases df.residual kmeans lm median
#' model.frame model.matrix na.fail p.adjust qnorm quantile rexp rf rnorm rpois terms
#' @importFrom utils setTxtProgressBar txtProgressBar
#'
#' @author Phillip B. Nicol <philnicol740@gmail.com>

scDist <- function(normalized_counts,
                   meta.data,
                   fixed.effects=NULL,
                   random.effects=c(),
                   clusters,
                   d=20,
                   truncate=FALSE,
                   min.count.per.cell=20,
                   weights=NULL,
                   method=c("EB_fdr", "EB_shrink", "debias"),
                   design=NULL) {

  method <- match.arg(method)

  # Check for matrix format
  if (!inherits(x = normalized_counts, what = "matrix")) {
    message("`normalized_counts` is not a matrix, converting now.")
    normalized_counts <- as.matrix(x = normalized_counts)
  }

  if (is.null(x = rownames(x = normalized_counts))) {
    stop("`normalized_counts` does not contain features as rownames.  Ensure feature names are present as rownames before running `scDist`.")
  }

  #Normalized counts currently in cells x genes
  normalized_counts <- t(normalized_counts)

  G <- ncol(normalized_counts)

  custom.design <- !is.null(design)
  if(custom.design) {
    if(length(fixed.effects) || length(random.effects)) {
      stop("Specify either `design` or `fixed.effects`/`random.effects`, not both.")
    }
    if(!inherits(design, "formula")) stop("`design` must be a model formula.")
    if(length(design) == 2L) {
      design <- as.formula(call("~", as.name("y"), design[[2]]),
                           env=environment(design))
    }
    if(!identical(design[[2]], as.name("y"))) {
      stop("The response in `design` must be `y` (the PC score), or omitted.")
    }
    predictors <- all.vars(design[[3]])
    if(any(predictors %in% c(".", "y"))) {
      stop("Use explicit predictor names in `design`; `.` and `y` are not predictors.")
    }
    missing.cols <- setdiff(predictors, colnames(meta.data))
    if(length(missing.cols)) {
      stop("Predictors missing from `meta.data`: ", paste(missing.cols, collapse=", "))
    }
    meta.cols <- match(predictors, colnames(meta.data))
    design.null <- NULL
    RE <- length(reformulas::findbars(design)) > 0L
    if(!length(attr(terms(reformulas::nobars(design)), "term.labels"))) {
      stop("The model needs a non-intercept fixed-effect coefficient.")
    }
  } else {
    design <- makeDesign(fixed.effects,random.effects)
    design.null <- makeDesign(fixed.effects[-1],random.effects)
    RE <- length(random.effects) > 0L
    meta.cols <- vapply(c(fixed.effects,random.effects),function(x) {
      which(colnames(meta.data)==x)
    }, integer(1))
  }
  data <- meta.data[,meta.cols, drop=FALSE]
  if(custom.design && any(!complete.cases(data))) {
    stop("Predictor columns in `meta.data` must be complete for a custom `design`.")
  }
  data$y <- rep(0,nrow(data))

  if(!is.null(weights)) {
    if(any(weights < 0)) {
      stop("Weights must be positive")
    }

    #weights <- sqrt(ncol(normalized_counts))*weights/(sqrt(sum(weights^2)))
  }

  if(min.count.per.cell < d) {
    warning("min.count.per.cell must be at least d, setting min.count.per.cell
            to d.")
    min.count.per.cell <- d
  }

  clusters <- meta.data[[clusters]]
  all_clusters <- sort(unique(clusters))
  distances <- c()
  res <- matrix(0,nrow=0,ncol=4)
  out <- list()
  out$vals <- list()
  p <- c()
  bar <- txtProgressBar(min=0,max=length(all_clusters),initial = 0)
  on.exit(close(bar))
  cntr <- 1
  for(i in all_clusters) {
    setTxtProgressBar(bar,cntr)
    cntr <- cntr+1
    ix <- which(clusters==i)
    normalized_counts.sub <- normalized_counts[ix,]
    #pca.sub <- prcomp(normalized_counts.sub)
    if(length(ix) < min.count.per.cell) {
      next
    }
    pca.sub <- prcomp_irlba(x=normalized_counts.sub,n=d)
    if(!is.null(weights)) {
      weighted.U <- pca.sub$rotation * sqrt(weights)
      weighted.scores <- normalized_counts.sub %*% weighted.U
      pca.sub$x <- weighted.scores
    }
    data.sub <- data[ix,]
    if(check_effects(data.sub)) {
      warning(paste0("Skipping cluster ", i,
                     " that has only one sampled level for a fixed or random effect."))
      next
    }
    vals <- pcDiff(pca.sub,data.sub,design,design.null,d,RE,truncate,method)
    vals$loadings <- pca.sub$rotation
    beta.hat <- pca.sub$rotation %*% vals$beta
    vals$beta.hat <- beta.hat
    out$vals[[i]] <- vals
    res <- rbind(res,c(vals$D.est,
                       vals$D.lb,
                       vals$D.ub,
                       vals$p.sum))
    rownames(res)[nrow(res)] <- i
  }
  res <- as.data.frame(res)
  #rownames(res) <- all_clusters
  colnames(res) <- c("Dist.",
                     "95% CI (low)",
                     "95% CI (upper)",
                     "p.val")
  out$results <- res
  out$design <- design
  out$gene.names <- colnames(normalized_counts)
  out$method <- method

  return(out)
}

pcDiff <- function(pca,
                   data,
                   design,
                   design.null,
                   d,
                   RE,
                   truncate,
                   method=c("EB_fdr", "EB_shrink", "debias")) {
  method <- match.arg(method)
  # Select before fitting so an aliased/dropped term cannot silently change the
  # target. Excluding the intercept also supports formulas such as y ~ 0 + x.
  data$y <- 0
  fixed.formula <- reformulas::nobars(design)
  fixed.frame <- model.frame(fixed.formula, data=data, na.action=na.fail)
  fixed.matrix <- model.matrix(fixed.formula, data=fixed.frame)
  if(any(!is.finite(fixed.matrix))) stop("The fixed-effects model matrix must be finite.")
  coefficient <- setdiff(colnames(fixed.matrix), "(Intercept)")[1]
  if(is.na(coefficient)) stop("The model needs a non-intercept fixed-effect coefficient.")
  if(qr(fixed.matrix)$rank < ncol(fixed.matrix)) {
    stop("The fixed-effects design is rank deficient; its coefficients are not identifiable.")
  }
  beta <- rep(0,d)
  beta_sd <- rep(0,d)
  dfs <- rep(0,d)
  for(i in 1:d) {
    data$y <- pca$x[,i]
    if(RE) {
      fit <- lmer(formula=design,data=data,REML=TRUE,
                  control = lmerControl(check.conv.singular="ignore"))
      sumfit <- summary(fit)
      dfs[i] <- sumfit$coefficients[coefficient,3]

    } else {
      fit <- lm(formula=design,data=data)
      dfs[i] <- df.residual(fit)
      sumfit <- summary(fit)
    }
    beta[i] <- sumfit$coefficients[coefficient,1]
    beta_sd[i] <- sumfit$coefficients[coefficient,2]
  }

  debiased <- debiasDistance(beta, beta_sd)
  D.post.med <- D.post.lb <- D.post.ub <- NA_real_
  if(method == "debias") {
    D.est <- debiased$distance
    D.lb <- debiased$lower
    D.ub <- debiased$upper
    interval.status <- debiased$status
    if(is.na(D.lb) || is.na(D.ub)) {
      warning(paste0("Debiased Wald interval unavailable: ", interval.status,
                     "; returning NA interval bounds."), call. = FALSE)
    }
  } else {
    beta.ash <- if(method == "EB_shrink") {
      ash(betahat=beta,sebetahat=beta_sd,method="shrink")
    } else {
      ash(betahat=beta,sebetahat=beta_sd)
    }
    beta.post <- get_post_sample(beta.ash,10^4)
    D.post <- apply(beta.post,1,function(b) {
      sqrt(sum(b^2))
    })
    D.post.med <- median(D.post)
    D.post.lb <- quantile(D.post, 0.025)
    D.post.ub <- quantile(D.post,0.975)
    D.est <- D.post.med
    D.lb <- D.post.lb
    D.ub <- D.post.ub
    interval.status <- "posterior credible interval"
  }

  #Estimate D
  D.hat <- debiased$squared
  if(truncate) {
    D.hat <- max(D.hat,0)
  }

  #Estimate standard error
  D.se <- debiased$se

  #Wald stat
  W <- sum((beta/beta_sd)^2)
  W.max <- max((beta/beta_sd)^2)

  #Monte carlo p-value
  mcreps <- 10^5
  mymax <- rep(0,mcreps)
  mysum <- rep(0,mcreps)
  for(i in 1:d) {
    myf <- rf(mcreps,df1=1,df2=dfs[i])
    mysum <- mysum+myf
    mymax <- ifelse(myf > mymax,myf,mymax)
  }
  p.sum <- (sum(mysum > W)+1)/(mcreps+1)
  p.max <- (sum(mymax > W.max)+1)/(mcreps+1)

  out <- list()
  out$D.hat <- D.hat
  out$D.hat.raw <- debiased$squared
  out$D.var <- debiased$variance
  out$D.se <- D.se
  out$method <- method
  out$coefficient <- coefficient
  out$D.est <- D.est
  out$D.lb <- D.lb
  out$D.ub <- D.ub
  out$D.interval.status <- interval.status
  out$W <- W
  out$beta <- beta
  out$beta_sd <- beta_sd
  out$lambda <- pca$sdev[1:d]
  out$scores <- pca$x[,1:d]
  out$data <- data
  out$dfs <- dfs
  out$p.sum <- p.sum
  out$p.max <- p.max
  out$D.post.med <- D.post.med
  out$D.post.lb <- D.post.lb
  out$D.post.ub <- D.post.ub
  out
}


# Approximate interval for the squared distance, transformed to distance units.
# The correction must use the raw estimate even if the displayed point estimate
# is truncated. A failed approximation must not become a spurious [0, 0] interval.
debiasDistance <- function(beta, beta_sd) {
  squared <- sum(beta^2 - beta_sd^2)
  variance <- sum(4 * pmax(beta^2 - beta_sd^2, 0) * beta_sd^2 + 2 * beta_sd^4)
  se <- lower <- upper <- NA_real_
  status <- "nonpositive or nonfinite variance estimate"
  if(is.finite(variance) && variance > 0) {
    se <- sqrt(variance)
    bounds <- squared + c(-1, 1) * qnorm(0.975) * se
    if(bounds[2] < 0) {
      status <- "empty intersection with nonnegative distances"
    } else {
      lower <- sqrt(max(bounds[1], 0))
      upper <- sqrt(bounds[2])
      status <- if(bounds[1] <= 0) "Wald interval includes zero" else "Wald interval"
    }
  }
  list(squared=squared, variance=variance, se=se,
       distance=sqrt(max(squared, 0)), lower=lower, upper=upper, status=status)
}


makeDesign <- function(fixed.effects, random.effects) {
  design <- "y~"
  for(i in fixed.effects) {
    if(i != fixed.effects[1]) {
      design <- paste0(design,"+",i)
    } else {
      design <- paste0(design, i)
    }
  }
  for(i in random.effects) {
    if(length(fixed.effects) > 0) {
      design <- paste0(design,"+(1|",i,")")
    } else {
      design <- paste0(design,"(1|",i,")")
    }
  }
  if(sum(c(length(fixed.effects),length(random.effects)))==0) {
    design <- "y~1"
  }
  as.formula(design)
}

check_effects <- function(data) {
  data.test <- subset(data,select=-y)
  levels <- apply(data.test, 2, function(x) length(table(x)))
  ifelse(any(levels < 2), TRUE, FALSE)
}

