library(GBTree)

set.seed(17)
n <- 20L
v <- seq(.1, .9, length.out = n)
x <- list(cbind(v, 1-v), cbind(.2 + .55*v, .8 - .55*v))
fold <- rep(1:10, each = 2L)
original_rng <- .Random.seed
truth <- matrix(c(0, 0, 1, 0), 2L)
work <- tempfile("gbtree-smoke-")
out <- gbtree(x, fold, alpha_grid = c(.5, 1), truth = truth, work_dir = work)
stopifnot(identical(.Random.seed, original_rng),
          identical(out$fold_id, fold),
          identical(out$selected_alpha, out$curve$alpha[which.min(out$curve$summed_oos_KL)]),
          identical(dim(out$posterior_mean_T), c(2L, 2L)),
          all(out$root_probability >= -1e-10),
          length(out$full_draws$chains) == 4L,
          all(vapply(out$full_draws$chains, function(z) sum(z$counts) == 40000, logical(1))),
          file.exists(file.path(work, "result.rds")))
protected <- tools::md5sum(file.path(work, "result.rds"))
err <- try(gbtree(x, fold, alpha_grid = .5, work_dir = work), silent = TRUE)
stopifnot(inherits(err, "try-error"), identical(protected, tools::md5sum(names(protected))))
