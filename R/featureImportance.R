
#' Gene contributions to a perturbation component
#'
#' Fit the scDist model to each gene and combine the estimated effect with
#' the absolute loading for a selected principal component.
#'
#' @param expr Normalized expression matrix with genes in rows and cells in columns.
#' @param meta.data Cell metadata in the same order as the columns of \code{expr},
#' containing a \code{cell_type} column.
#' @param scd A fitted object returned by \code{scDist()}.
#' @param cluster Cell-type name to analyze.
#' @param component Principal component index.
#' @return A list containing \code{FI}, the gene contribution scores;
#' \code{plot}, a ggplot object; and \code{pval}, unadjusted gene-level p-values.
#' @export
featureImportance <- function(expr,
                              meta.data,
                              scd,
                              cluster,
                              component) {

  ixs <- which(meta.data$cell_type == cluster)
  expr <- expr[,ixs]
  #expr_diff <- rep(0, nrow(expr))
  data.sub <- scd$vals[[cluster]]$data
  diffexpr <- vapply(1:nrow(expr),FUN.VALUE=numeric(2),function(i) {
    print(i)
    data.sub$y <- expr[i,]
    mixed <- length(reformulas::findbars(scd$design)) > 0L
    fit <- if(mixed) lmerTest::lmer(formula=scd$design, data=data.sub) else
      lm(formula=scd$design, data=data.sub)
    coefficients <- summary(fit)$coefficients
    target <- scd$vals[[cluster]]$coefficient
    if(is.null(target)) target <- setdiff(rownames(coefficients), "(Intercept)")[1]
    c(coefficients[target, 1], coefficients[target, if(mixed) 5 else 4])
  })

  expr_diff <- diffexpr[1,]
  pval <- diffexpr[2,]

  loadings <- scd$vals[[cluster]]$loadings[,component]
  FI <- abs(loadings)*expr_diff
  names(FI) <- rownames(expr)

  df <- data.frame(x=loadings,y=expr_diff)
  up5 <- order(expr_diff)[1:5]
  down5 <- order(expr_diff,decreasing=TRUE)[1:5]
  df$label <- ifelse(1:nrow(expr) %in% c(up5,down5), names(FI), "")
  df$color <- ifelse(1:nrow(expr) %in% c(up5,down5), "red", "grey")
  df$alpha <- ifelse(1:nrow(expr) %in% c(up5,down5), 1, 0.75)

  p <- ggplot(df,aes(x=x,y=y,color=color,alpha=alpha,
                     label=label))
  p <- p+scale_color_manual(values=c("grey","red"))
  p <- p + geom_point()
  p <- p + ggrepel::geom_text_repel(max.overlaps=Inf)
  p <- p + geom_hline(yintercept=0,color="blue",
                      linetype="dashed")
  p <- p + geom_vline(xintercept=0,color="blue",
                      linetype="dashed")
  p <- p + theme_linedraw()
  p <- p + xlab("Loading")+ylab("Normalized expr. difference")
  p <- p + guides(color="none",alpha="none")
  p

  out <- list()
  out$FI <- FI
  names(pval) <- names(FI)
  out$plot <- p
  out$pval <- pval
  return(out)
}
