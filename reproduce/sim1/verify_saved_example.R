# Independently recover the archived chain case's selected alpha and directed
# metrics. No fit is run. The matching raw data are included in the RDS.
argv <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", argv, value = TRUE)[1]),
                             mustWork = TRUE))
z <- readRDS(file.path(here, "chain_w050_rep001.rds"))
truth <- z$truth > 0
pred <- z$estimate > 0
stopifnot(identical(dim(truth), c(6L, 6L)), identical(dim(pred), dim(truth)),
          !any(diag(truth)), !any(diag(pred)),
          length(z$fold_id) == 100L, setequal(z$fold_id, 1:10),
          identical(unname(vapply(z$node_data, ncol, integer(1))), c(20L, 25L, 30L, 35L, 40L, 45L)),
          all(vapply(z$node_data, nrow, integer(1)) == 100L),
          length(z$alpha_grid) == 59L, length(z$cv_loss) == 59L,
          all(is.finite(z$cv_loss)))
i <- row(truth) != col(truth)
t <- truth[i]
h <- pred[i]
tp <- sum(t & h)
fp <- sum(!t & h)
fn <- sum(t & !h)
tn <- sum(!t & !h)
d <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
recover <- c(TPR = tp / (tp + fn), FDR = if (tp + fp) fp / (tp + fp) else 0,
             MCC = if (d) (tp * tn - fp * fn) / d else 0)
alpha <- z$alpha_grid[which.min(z$cv_loss)]
stopifnot(all.equal(alpha, z$selected_alpha, tolerance = 1e-12),
          all.equal(recover, z$metrics, tolerance = 1e-12))
cat("Saved case:", z$case_id, "\n")
cat("Selected alpha:", alpha, "\n")
print(which(pred, arr.ind = TRUE))
print(recover)
cat("PASS: archived 59-value CV minimum and directed recovery.\n")
