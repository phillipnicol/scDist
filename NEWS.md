## Version 1.2.0 December 5, 2026

* Accept a model formula via `scDist(design = ~ condition + (1 | patient))`.
  The first non-intercept fixed-effect coefficient defines the distance and test;
  its name is returned in `vals[[cluster]]$coefficient`. The argument is optional;
  existing calls using `fixed.effects` and `random.effects` remain supported.
* Add `method` to `scDist()`: `"EB_fdr"` preserves the original ASH estimator
  (default), `"EB_shrink"` uses ASH's shrinkage settings, and `"debias"` reports
  the variance-corrected distance with an approximate Wald interval.
* Use a nonnegative positive-part variance estimate for the squared distance
  (`D.var` and `D.se`). Unavailable debiased intervals return `NA` bounds with a warning.
* Update `featureImportance()` to use the selected coefficient for custom models
  and support ordinary linear models without random effects.
* Add regression tests for estimator choices, formula designs, and interval
  boundary cases. Update the README demo to show debiased estimates alongside
  the true simulated distances.
* Complete dependency and license declarations, document `featureImportance()`,
  and correct the cell-count argument documentation for cell-type comparisons.

## Version 1.1.5 November 10, 2025

This update completes the code for `condition_v_celltype_distance()` based on Issue #11. 

## Version 1.1.4 November 24, 2024

This update adds labels to `distGenes` to help users better interpret the 
direction of the expression change for each gene.

## Version 1.1.3 October 21, 2024

This update adds code to automatically skip cell types where any fixed or random effects have only one sampling level. 

## Version 1.1.2 September 15, 2024

This update improves the functions in `plotting.R`, adds input checking to `scDist()`, and adds some missing documentation. See PR 8 and 10. 

## Version 1.1.1 September 4, 2024

This update primarily addresses bugs in `distGenes`.

## Version 1.1.0 July 10, 2024

This update contains new functionality for post-hoc analysis and simulated data.

**New functionality:** 

* The `distGenes` function can be used to visualize the genes associated with
the perturbation.
* The generation of simulated data is simplified with the `simData` function.
* The `scDist_tree` function performs the analysis at different resolutions
of a given clustering. 
* `condition_v_celltype_distance` compares the condition perturbation to the 
inter-cell-type distances, providing a possible way to diagnose issues in 
annotation. 

**Changes to existing functionality:**

* The `scDist` function now has a `weights` argument to allow different genes
to be weighted differently in the calculation of the distance. 

## Version 1.0.0 May 26, 2023

Initial release 
