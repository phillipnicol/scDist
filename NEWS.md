## Version 1.2.0 December 5, 2026

This update adds model formulas and alternative distance estimators to `scDist()`.

**New functionality:**

* The `design` argument can be used to specify fixed and random effects with a
model formula.
* The `method` argument allows users to choose between the original empirical
Bayes estimator (`"EB_fdr"`), alternative shrinkage settings (`"EB_shrink"`), and a
variance-corrected distance estimate with an approximate Wald interval (`"debias"`).

**Changes to existing functionality:**

* The `featureImportance` function now supports custom model formulas and models
without random effects.
* The variance estimate for the squared distance is corrected and constrained to
be nonnegative.
* The README demo now shows the estimated and true simulated distances together.
* This update also adds regression tests, completes dependency and license
declarations, and adds missing documentation.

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
