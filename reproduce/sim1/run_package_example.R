# Optional new fit using the RELEASED package on exactly one saved dataset.
# It is not a bit-for-bit reproduction of the historical exact-enumeration fit.
argv <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", argv, value = TRUE)[1]),
                             mustWork = TRUE))
if (!requireNamespace("GBTree", quietly = TRUE)) stop("Install GBTree before running this example.")
z <- readRDS(file.path(here, "chain_w050_rep001.rds"))
path <- tempfile("GBTree-sim1-fit-")
fit <- GBTree::gbtree(z$node_data, fold_id = z$fold_id, alpha_grid = z$alpha_grid,
                     seed = 17L, truth = z$truth, work_dir = path)
cat("New package fit on", z$case_id, "with example seed 17.\n")
cat("New alpha:", fit$selected_alpha, "; archived alpha:", z$selected_alpha, "\n")
cat("Numerical checks passed:", fit$numerical_ok, "\n")
print(fit$modal_T)
print(fit$posterior_mean_T)
print(fit$recovery)
cat("New fit files:", path, "\n")
