# Verify only the GBDT Simulation 1 summaries from frozen per-case metrics.
# No package installation, simulation, EM, CV, or graph sampling is needed.
argv <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", argv, value = TRUE)[1]),
                             mustWork = TRUE))
x <- read.csv(file.path(here, "case_metrics.csv"), stringsAsFactors = FALSE)
ref <- read.csv(file.path(here, "table1_reference.csv"), stringsAsFactors = FALSE)
keys <- c("w1", "shape")
metrics <- c("TPR", "FDR", "MCC")
stopifnot(nrow(x) == 900L, !anyDuplicated(x$case_id),
          !anyDuplicated(x[c(keys, "replicate")]),
          all(x$method == "GBDT"), all(ref$method == "GBDT"),
          setequal(x$w1, c(.05, .5, .95)),
          setequal(x$shape, c("chain_plus_singleton", "star", "branching")),
          all(x$replicate %in% 1:100),
          all(is.finite(as.matrix(x[metrics]))),
          all(x$TPR >= 0 & x$TPR <= 1), all(x$FDR >= 0 & x$FDR <= 1),
          all(abs(x$MCC) <= 1))
groups <- split(x, interaction(x[keys], drop = TRUE))
stopifnot(length(groups) == 9L, all(vapply(groups, nrow, integer(1)) == 100L))
out <- do.call(rbind, lapply(groups, function(g) {
  stopifnot(setequal(g$replicate, 1:100))
  a <- as.list(g[1, keys])
  for (m in metrics) {
    a[[paste0(m, "_mean")]] <- mean(g[[m]])
    a[[paste0(m, "_sd")]] <- sd(g[[m]])
  }
  as.data.frame(a)
}))
stat <- setdiff(names(out), keys)
z <- merge(out, ref, by = keys, suffixes = c(".calculated", ".table"))
stopifnot(nrow(ref) == 9L, !anyDuplicated(ref[keys]), nrow(z) == 9L)
failures <- 0L
for (m in stat) {
  # Compare unrounded statistics to the manuscript's three-decimal precision.
  err <- abs(z[[paste0(m, ".calculated")]] - z[[paste0(m, ".table")]])
  bad <- !is.finite(err) | err > 0.0005 + 1e-12
  if (any(bad)) {
    failures <- failures + sum(bad)
    print(z[bad, c(keys, paste0(m, c(".calculated", ".table")))], row.names = FALSE)
  }
}
cat(sprintf("\nChecked %d printed statistics against %d historical case records.\n",
            nrow(z) * length(stat), nrow(x)))
if (failures) stop(failures, " statistics disagree with the frozen manuscript snapshot.", call. = FALSE)
out <- out[order(out$w1, match(out$shape, c("chain_plus_singleton", "star", "branching"))), ]
display <- out[keys]
for (m in metrics) {
  display[[m]] <- sprintf("%.3f (%.3f)", out[[paste0(m, "_mean")]], out[[paste0(m, "_sd")]])
}
print(display, row.names = FALSE)
cat("\nPASS: 900 saved GBDT cases, nine conditions, 27 mean (SD) entries.\n")
cat("This checks aggregation of historical GBDT outputs, not a model refit.\n")
