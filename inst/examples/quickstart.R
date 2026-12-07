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

print(fit$selected_alpha)
print(fit$curve)
print(fit$modal_T)
print(fit$posterior_mean_T)
print(fit$root_probability)
print(fit$numerical_ok)
