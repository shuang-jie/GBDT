# GBDT

**Generalized Bayes learning of directed trees for multivariate
compositional data**

GBDT is an R package for learning directional predictive relationships
among paired compositions. Each node is an entire composition, such as a
microbial community at one site. Nodes may have different numbers of
components, and observed zeros need not be replaced.

The package fits candidate mean models using Kullback–Leibler loss. It
selects the learning rate by ten-fold cross-validation with stratified
mixture importance sampling, then uses Markov chain Monte Carlo to
summarize the final full-data distribution over graphs. An edge
describes a fitted predictive relationship, not an intervention or
causal direction.

## Installation

Install GBDT from GitHub, then load it in R:

``` r
install.packages("remotes")
remotes::install_github("shuang-jie/GBDT")
library(GBDT)
```

GBDT requires R 4.1 or newer and a C++17 toolchain for building from
source.

## Start with paired compositions

Pass a list of matrices to
[`gbtree()`](https://shuang-jie.github.io/GBDT/reference/gbtree.md).
Each matrix represents one node. Its rows must correspond to the same
observations, in the same order, across all matrices. Each row must have
positive total mass. The function returns the selected learning rate, a
representative graph, estimated edge and root probabilities, and
numerical diagnostics.

The [quick
start](https://shuang-jie.github.io/GBDT/articles/quickstart.md) uses
two synthetic nodes and a deliberately small learning-rate grid to
demonstrate the interface. It does not use participant data or reproduce
a manuscript simulation.

The [Simulation 1 user
instructions](https://github.com/shuang-jie/GBDT/blob/main/reproduce/sim1/README.md)
explain how to verify the saved GBDT results without refitting the
simulation.

## License

GBDT is released under the [MIT
License](https://github.com/shuang-jie/GBDT/blob/main/LICENSE.md).
Copyright (c) 2026 Shuangjie Zhang.

## Citation

Shuangjie Zhang, Hengrui Luo, Bani K. Mallick, and Yang Ni. *Generalized
Bayes learning of directed trees for multivariate compositional data*.
Manuscript.
