# Get started with GBTree

GBTree takes a list of paired compositional matrices and estimates a
distribution over directed trees or forests. Rows represent
observations, columns are components, and each matrix is a node. Match
observations across nodes before fitting. The matrices may have
different numbers of columns.

## A two-node example

The following data are synthetic. We use a short learning-rate grid to
demonstrate the interface, not to recommend calibration settings for a
study.

``` r
library(GBTree)

N <- 20L
v <- seq(0.1, 0.9, length.out = N)
node_data <- list(
  site_a = cbind(v, 1 - v),
  site_b = cbind(0.2 + 0.55 * v, 0.8 - 0.55 * v)
)
fold_id <- rep(seq_len(10L), each = 2L)

fit <- gbtree(
  node_data,
  fold_id = fold_id,
  seed = 17L,
  alpha_grid = c(0.5, 1),
  work_dir = tempfile("GBTree-example-")
)
```

## Read the result

``` r
fit$selected_alpha
fit$curve
fit$modal_T
fit$posterior_mean_T
fit$root_probability
fit$numerical_ok
```

- `modal_T` is the representative directed adjacency matrix. Rows are
  parents and columns are children.
- `posterior_mean_T` contains estimated probabilities for those edge
  assignments. `root_probability` gives the estimated probability that
  each node has no parent.
- `numerical_ok` records whether the configured numerical checks passed.
  It does not establish scientific validity or causal direction.

The matrix order follows the order of the node list. The fit writes to a
new directory and will not overwrite an existing fit. For historical
replay, keep the original data, folds, seeds, and learning-rate grid.
See the [function
reference](https://shuang-jie.github.io/GBDT/reference/gbtree.md) for
the arguments and computation settings.

The same example is provided as a runnable script in the package:

``` r
source(system.file("examples", "quickstart.R", package = "GBTree"))
```
