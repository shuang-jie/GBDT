# Fit a GBTree forest

Fit compositional local models, choose the learning rate by ten-fold
cross-validation with stratified mixture importance sampling, and
summarize the full-data forest distribution with graph MCMC.

## Usage

``` r
gbtree(node_data, fold_id = NULL, seed = 1L, fold_seed = seed,
       case_index = 1L, alpha_grid = NULL, truth = NULL,
       work_dir = NULL, saved_em_dir = NULL)
```

## Arguments

- node_data:

  List of 2 to 16 nonnegative sample-by-part matrices with aligned rows.
  All rows must have positive total mass. Part counts may differ across
  nodes. Rows are normalized internally.

- fold_id:

  The original ten fold assignments, numbered 1 through 10. If omitted,
  folds are generated from `fold_seed`. To reproduce an archived fit,
  supply the saved assignments.

- seed:

  Seed used for the final graph chains; use the archive's `mcmc_seed`
  for a historical replay.

- fold_seed:

  Seed for generating folds when `fold_id` is absent.

- case_index:

  Case index in the MIS seed schedule. For a historical replay this is
  the row number of the case in the original 900-case design, not its
  replicate number.

- alpha_grid:

  Ascending candidate learning rates. `NULL` uses the archived 59-value
  grid. All candidates must satisfy \\n\_{\mathrm{train}}\alpha \> 1\\
  in every fold.

- truth:

  Optional 0/1 directed-forest adjacency matrix with parent rows and
  child columns. Used only for post-fit recovery metrics, never for
  calibration or inference.

- work_dir:

  New directory under an existing parent for intermediate and final RDS
  files. The default uses a temporary directory. An existing output
  directory is never reused or overwritten.

- saved_em_dir:

  Optional original MIS case directory with its `generated_data.rds` and
  all eleven EM-fit collections. The archived data, folds, fit
  signatures and fitted likelihoods are checked. Files are read only; CV
  importance sampling and final graph MCMC still run.

## Details

The package uses the frozen working count of 100, original EM
convergence settings, and four independent MIS batches at each grid
value. The original per-stratum quotas are 128,000 at 0.0112 and 12,800
elsewhere. After selecting the first minimum of the summed held-out KL
curve, the final graph sampler runs four chains of 400,000 iterations,
with 200,000 burn-in iterations and thinning by five. Finite numerical
checks are reported separately from graph recovery. Samples are stored
as counts, not as a time-ordered chain.

## Value

A list containing the calibration curve and selected learning rate,
modal adjacency matrix, posterior edge matrix, root probabilities,
optional recovery metrics, numerical checks, final chain counts, and the
output directory.
