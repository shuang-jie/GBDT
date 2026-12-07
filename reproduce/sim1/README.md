# Simulation 1 user instructions

These materials verify GBDT only. Simulation 1 has 900 saved synthetic
datasets, with six nodes, 100 observations per
dataset, and 100 replicates for each of the nine combinations of forest shape
and generating parent weight. These are the manuscript's chain plus singleton,
star, and branching designs. They are not the older fragmented design.

From the downloaded repository's top directory, run these commands in a terminal:

```sh
Rscript --vanilla reproduce/sim1/verify_sim1.R
Rscript --vanilla reproduce/sim1/verify_saved_example.R
```

Both checks use base R and work offline. The first recomputes the 27
GBDT mean (SD) entries for Simulation 1 from the archived per-replicate
directed-edge metrics and compares them to the manuscript's printed values.
The second independently recovers the
selected learning rate from all 59 saved losses and recomputes directed
recovery from the saved graph and truth for the first chain replicate at
parent weight 0.50. The included RDS contains that replicate's original
compositions, ten-fold labels, truth, archived curve, and graph.

To verify the included files on macOS, run
`(cd reproduce/sim1 && shasum -a 256 -c SHA256SUMS)`.

These are checks of archived outputs, not reruns of the original fits. The
900 full input datasets are archived separately. This compact folder
contains one worked input dataset and GBDT's per-case metrics. It does not
provide an end-to-end rerun of the full simulation.

## Optional package run on the same dataset

Install GBDT from the release corresponding to this guide. For version 0.1.0,
use `remotes::install_github("shuang-jie/GBDT@v0.1.0")` in R.
On a machine with R, the package dependencies, and a C++17 toolchain, run:

```sh
Rscript --vanilla reproduce/sim1/run_package_example.R
```

This starts a new fit using the saved data, folds and 59-value grid. It is not
the quick check. The archived chain result uses exact forest enumeration; the
package uses stratified mixture importance sampling for CV and graph MCMC for
the final fit. The new fit uses an example seed. Exact equality to the archived
loss curve, selected alpha, and posterior summaries is not required or claimed.
