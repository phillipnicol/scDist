scDist: Robust identification of perturbed cell types in single-cell
RNA-seq data
================
R package version 1.2.0

## Overview

`scDist` is an R package that estimates the distance between cell
populations in high-dimensional gene-expression space. It can be used to
measure which cell types change the most between two experimental
conditions (e.g., treated vs control). When there are multiple
replicates (i.e., patients), `scDist` uses linear-mixed effects models
to correct for sample-to-sample variability.

To run `scDist` you will need a normalized expression matrix and
metadata assigning each cell to a condition and cluster. A simulated
demo is provided below.

If you use `scDist` in your work, please cite:

Nicol, P.B., Paulson, D., Qian, G., Liu, X.S., Irizarry, R.A., and Sahu,
A.D. (2024). Robust identification of perturbed cell types in
single-cell RNA-seq data. *Nature Communications*. Vol 15(7610).
<https://doi.org/10.1038/s41467-024-51649-3>.

## System Requirements

`R` is required to use `scDist`. In development, `R` version 4.0.0 and
greater were used, but there may be compatibility with previous
versions.

## Installation

From the R console, `devtools::install_github("phillipnicol/scDist")`.
Installation should take less than a minute on a standard machine.

## Demo

The input to `scDist` is a normalized count matrix and correpsonding
metadata that describes what condition and patient each cell belongs to.
In this demo, we create a simulated dataset with 10 cell types. The demo
should take less than a minute to run on a standard machine. The code is
also modifiable to see how `scDist` performs for different parameter
values.

``` r
library(scDist)
set.seed(1126490984)
```

Generate simulated data with 10 cell types and 5 patients in each group:

``` r
sim <- simData(nct=10,N1=5,N2=5)

dim(sim$Y) #Normalized counts
```

    ## [1] 1000 5100

``` r
rownames(sim$Y) <- 1:1000
head(sim$meta.data)
```

    ##   response patient clusters
    ## 1        1       1        a
    ## 2        1       1        a
    ## 3        1       1        a
    ## 4        1       1        a
    ## 5        1       1        a
    ## 6        1       1        a

Now we apply scDist:

``` r
out <- scDist(sim$Y,sim$meta.data,fixed.effects = "response",
              random.effects="patient",
              clusters="clusters",
              method = "debias")
```

    ## ================================================================================

The default, `method="EB_fdr"`, implements the empirical Bayes shrinkage
of coefficients described in the manuscript. The alternative,
`method="debias"`, provides a variance-corrected distance estimate.
Exploratory simulations suggest that it can improve distance estimation
in some settings with few biological replicates.

Alternatively, specify the model directly with `design`, omitting
`fixed.effects` and `random.effects`:

``` r
out <- scDist(sim$Y, sim$meta.data, clusters = "clusters",
              design = ~ response + (1 | patient), method = "debias")
```

The response is the current PC score (`y`), so
`y ~ response + (1 | patient)` also works. Formulas support
transformations, interactions, and random slopes. All predictors must be
in `meta.data`. The first non-intercept fixed-effect coefficient defines
the distance and test; inspect `out$vals[["a"]]$coefficient` to see its
name. For multi-level factors this uses one contrast, not a joint test.
For transformed or interacting predictors, use
`distGenes(out, cluster = "a", add_reference_group = FALSE)` to omit the
default binary-group labels.

The results data frame gives a summary of the estimated distance and
uncertainty for each cell type

``` r
out$results
```

    ##       Dist. 95% CI (low) 95% CI (upper)        p.val
    ## a 31.367945    29.435148       33.18837 0.0000099999
    ## b  4.827215     0.000000       11.97972 0.0046799532
    ## c  4.703484     0.000000       12.84414 0.4477855221
    ## d 11.217252     3.748155       15.41444 0.0000099999
    ## e 15.900259    12.137053       18.92956 0.0000099999
    ## f  4.013181     0.000000       12.99349 0.9469405306
    ## g 31.342881    29.515737       33.06922 0.0000099999
    ## h 19.956883    16.810551       22.67068 0.0000099999
    ## i 12.983513     7.714470       16.66224 0.0000099999
    ## j 12.590011     6.613850       16.53099 0.0000099999

The true distances are

``` r
names(sim$D.true) <- letters[1:length(sim$D.true)]
sim$D.true
```

    ##         a         b         c         d         e         f         g         h 
    ## 31.497609  4.408609  5.153658 10.700209 15.551271  2.764961 31.310492 19.893417 
    ##         i         j 
    ## 13.349565 13.045934

We can also plot the estimates and intervals, with the true distances
shown as blue diamonds:

``` r
true_distances <- data.frame(
  cell_type = names(sim$D.true),
  dist = unname(sim$D.true)
)

DistPlot(out) +
  ggplot2::geom_point(
    data = true_distances,
    mapping = ggplot2::aes(x = cell_type, y = dist),
    inherit.aes = FALSE, color = "blue", shape = 18, size = 3
  ) +
  ggplot2::labs(caption = "Red circles: estimates; blue diamonds: true distances.")
```

![](README_files/figure-gfm/unnamed-chunk-6-1.png)<!-- -->

To get a plot of genes that are associated with the perturbation use
`distGenes`:

``` r
distGenes(out, cluster = "a")
```

![](README_files/figure-gfm/unnamed-chunk-7-1.png)<!-- -->
