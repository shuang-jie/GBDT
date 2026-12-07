# The production defaults are part of the reproducibility contract.
.gbtree_grid <- function() {
    sort(unique(round(c(
        seq(.05, .6, .025), seq(.05, 1, .05), 1.25, 1.5, 2, 2.5, 3,
        seq(.015, .1, .005), .0112, .0115, .012, .0125, .013, .0135, .014, .0145
    ), 6)))
}

.gbtree_seed <- function(index, ai, batch) {
    as.integer(100000000 + index * 2000000 + ai * 10000 + batch)
}

.gbtree_int <- function(x, name, lo, hi = .Machine$integer.max) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x != floor(x) || x < lo || x > hi) stop("Invalid ", name, ".", call. = FALSE)
    as.integer(x)
}

.gbtree_components <- function(models, H, p) {
    ll <- dm <- loss <- matrix(0, p, p + 1L)
    A <- vector("list", p)
    for (j in seq_len(p)) {
        A[[j]] <- matrix(0, p + 1L, nrow(H[[j]]))
        for (pa in c(0L, setdiff(seq_len(p), j))) {
            m <- models[[.gbo_key(j, pa)]]
            ll[j, pa + 1L] <- m$multinomial_loglik
            dm[j, pa + 1L] <- m$num_parameters
            v <- .gbo_kl(H[[j]], .gbo_predict(m, H))
            A[[j]][pa + 1L, ] <- v
            loss[j, pa + 1L] <- sum(v)
        }
    }
    list(loglik = ll, dimension = dm, heldout_loss = loss, A = A)
}

.gbtree_read_models <- function(path, signature, D, C) {
    p <- length(D)
    models <- list()
    for (j in seq_len(p)) for (pa in c(0L, setdiff(seq_len(p), j))) {
        file <- file.path(path, sprintf("node_%03d_parent_%03d.rds", j, pa))
        if (!file.exists(file)) stop("Missing archived EM file: ", file)
        m <- .gbo_read(file, signature)$model
        stopifnot(m$child == j, m$parent == pa, isTRUE(m$em$converged),
                  m$em$iterations <= 100000L)
        P <- .gbo_predict(m, D)
        P0 <- pmax(P, 1e-300)
        P0 <- P0 / rowSums(P0)
        cj <- C[[j]]
        ll <- sum(lgamma(rowSums(cj)+1)-rowSums(lgamma(cj+1))+rowSums(cj*log(P0)))
        d <- if (pa == 0L) ncol(D[[j]])-1L else ncol(D[[j]])+ncol(D[[pa]])*(ncol(D[[j]])-1L)
        if (!identical(dim(P), dim(m$fitted_compositions)) ||
            max(abs(P-m$fitted_compositions)) >= 1e-7 ||
            abs(ll-m$multinomial_loglik) >= 1e-7 || m$num_parameters != d ||
            abs(sum(m$eta)-1) >= 1e-8 || any(m$eta < 0) || any(m$w < 0) ||
            abs(sum(m$w)-1) >= 1e-8 ||
            (pa != 0L && (any(m$M < 0) || max(abs(colSums(m$M)-1)) >= 1e-8)))
            stop("Archived EM model does not match its training data: ", file)
        models[[.gbo_key(j, pa)]] <- m
    }
    models
}

.gbtree_cv_alpha <- function(components, n, alpha, index, ai, quota) {
    K <- length(components)
    S <- lapply(seq_len(K), function(k) {
        c <- components[[k]]
        fg_scores(c$loglik, c$dimension, n[k], alpha)
    })
    losses <- lapply(components, "[[", "heldout_loss")
    refs <- lapply(S, stable_forest_reference_v1)
    runs <- lapply(1:4, function(r) {
        z <- pf_sample(S, quota, .gbtree_seed(index, ai, r))
        fg_reconstruct(z, S, losses)[c("marginals", "fold_loss", "weight_ESS")]
    })
    run_curve <- numeric(4)
    ref_curve <- 0
    diagnostics <- lapply(seq_len(K), function(k) {
        m <- simplify2array(lapply(runs, function(run) run$marginals[[k]]))
        target <- refs[[k]]$marginal_child_parent
        run_curve <<- run_curve + vapply(runs, function(run) run$fold_loss[k], numeric(1))
        ref_curve <<- ref_curve + sum(target * losses[[k]])
        data.frame(fold = k, alpha = alpha,
                   mean_T_error = max(abs(apply(m, c(1, 2), mean) - target)),
                   run_range = max(apply(m, c(1, 2), function(v) diff(range(v)))),
                   minimum_weight_ESS = min(vapply(runs, function(run) run$weight_ESS[k], numeric(1))))
    })
    list(loss = mean(run_curve), run_losses = run_curve, benchmark = ref_curve,
         diagnostics = do.call(rbind, diagnostics))
}

.gbtree_recovery <- function(T, truth) {
    x <- T[row(T) != col(T)] > 0
    y <- truth[row(truth) != col(truth)] > 0
    tp <- sum(x & y); fp <- sum(x & !y); tn <- sum(!x & !y); fn <- sum(!x & y)
    den <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    c(TPR = if (tp + fn) tp / (tp + fn) else NA_real_,
      FDR = if (tp + fp) fp / (tp + fp) else 0,
      MCC = if (den) (tp * tn - fp * fn) / den else 0,
      exact_graph = as.numeric(all(x == y)))
}

gbtree <- function(node_data, fold_id = NULL, seed = 1L, fold_seed = seed,
                   case_index = 1L, alpha_grid = NULL, truth = NULL,
                   work_dir = NULL, saved_em_dir = NULL) {
    D <- .gbo_validate(node_data)
    N <- nrow(D[[1]])
    p <- length(D)
    K <- 10L
    if (p > 16L || N < K) stop("Use 2 to 16 nodes and at least ten observations.")
    seed <- .gbtree_int(seed, "seed", 1)
    fold_seed <- .gbtree_int(fold_seed, "fold_seed", 1)
    case_index <- .gbtree_int(case_index, "case_index", 1, 1023)
    rng <- RNGkind()
    had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_rng <- if (had_rng) get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
        do.call(RNGkind, as.list(rng))
        if (had_rng) assign(".Random.seed", old_rng, envir = .GlobalEnv)
        else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
            rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    if (is.null(fold_id)) {
        set.seed(fold_seed)
        fold_id <- integer(N)
        fold_id[sample.int(N)] <- rep(seq_len(K), length.out = N)
    }
    if (!is.numeric(fold_id) || length(fold_id) != N || anyNA(fold_id) ||
        !all(fold_id %in% seq_len(K)) || !all(seq_len(K) %in% fold_id))
        stop("fold_id must contain ten nonempty folds numbered 1 to 10.")
    fold_id <- as.integer(fold_id)
    n <- N - tabulate(fold_id, K)
    if (is.null(alpha_grid)) alpha_grid <- .gbtree_grid()
    if (!is.numeric(alpha_grid) || !length(alpha_grid) || length(alpha_grid) > 1000L ||
        any(!is.finite(alpha_grid)) || any(alpha_grid <= 0) ||
        is.unsorted(alpha_grid, strictly = TRUE) || min(alpha_grid)*min(n) <= 1)
        stop("Supply an ascending positive alpha_grid with n_train * alpha > 1 in every fold.")
    if (!is.null(truth) && (!is.matrix(truth) || !identical(dim(truth), c(p,p)) ||
        anyNA(truth) || !all(truth %in% c(0,1)) || any(diag(truth) != 0) ||
        any(colSums(truth) > 1) || !.gbo_valid(vapply(seq_len(p), function(j) {
            k <- which(truth[,j] != 0); if (length(k)) k else 0L
        }, integer(1))))) stop("truth must be a directed-forest adjacency matrix (parent rows).")
    archive_sig <- NULL
    if (!is.null(saved_em_dir)) {
        saved_em_dir <- normalizePath(saved_em_dir, mustWork = TRUE)
        archived_input <- readRDS(file.path(saved_em_dir, "generated_data.rds"))
        stopifnot(identical(archived_input$simulation$node_data, node_data),
                  identical(as.integer(archived_input$fold_id), fold_id))
        f <- file.path(saved_em_dir, "full/em/node_001_parent_000.rds")
        archive_sig <- readRDS(f)$signature
        stopifnot(identical(archive_sig$job, archived_input$job),
                  as.numeric(archived_input$job$mcmc_seed) == seed)
        source_checksum <- unname(tools::md5sum(file.path(saved_em_dir, "generated_data.rds")))
    }
    if (is.null(work_dir)) work_dir <- tempfile("GBTree-run-")
    if (!is.character(work_dir) || length(work_dir) != 1L || is.na(work_dir) ||
        !nzchar(work_dir) || !dir.exists(dirname(work_dir)))
        stop("work_dir must name a new directory under an existing parent.")
    work_dir <- file.path(normalizePath(dirname(work_dir), mustWork = TRUE),
                          basename(work_dir))
    if (!is.null(saved_em_dir) && startsWith(paste0(work_dir,"/"), paste0(saved_em_dir,"/")))
        stop("work_dir must be outside the original archived case directory.")
    if (!dir.create(work_dir, showWarnings = FALSE))
        stop("work_dir must be a new directory. Existing results are not overwritten.")
    work_dir <- normalizePath(work_dir, mustWork = TRUE)

    task <- list(signature = list(version = "GBTree-0.1.0", fold_id = fold_id,
                                  input_md5 = .gbo_hash(node_data)),
                 settings = list(seed = seed, em_caps = c(10000L, 50000L, 100000L),
                                 em_eps = 1e-8, allow_capped_em = FALSE,
                                 full_iterations = 400000L, full_burnin = 200000L, thin = 5L))
    backend <- list(EMalgorithm_adaptive_cpp = EMalgorithm_adaptive_cpp,
                    CDT_large_block_gibbs_cached = gbtree_full_native)
    C <- lapply(D, .gbo_counts, total = 100L)
    fits <- function(D, C, part) {
        if (is.null(saved_em_dir))
            .gbo_models(D, C, file.path(work_dir, part, "em"), task, backend)
        else .gbtree_read_models(file.path(saved_em_dir, part, "em"), archive_sig, D, C)
    }
    components <- vector("list", K)
    for (k in seq_len(K)) {
        subset <- function(x, keep) lapply(x, function(y) y[keep,,drop = FALSE])
        M <- fits(subset(D, fold_id != k), subset(C, fold_id != k), sprintf("fold_%02d", k))
        components[[k]] <- .gbtree_components(M, subset(D, fold_id == k), p)
        .gbo_atomic(components[[k]], file.path(work_dir, sprintf("COMPONENT_%02d.rds", k)))
    }
    cv <- lapply(seq_along(alpha_grid), function(ai) {
        a <- alpha_grid[ai]
        z <- .gbtree_cv_alpha(components, n, a, case_index, ai,
                             if (a == .0112) 128000L else 12800L)
        .gbo_atomic(z, file.path(work_dir, sprintf("ALPHA_%03d.rds", ai)))
        z
    })
    curve <- data.frame(alpha = alpha_grid,
                        summed_oos_KL = vapply(cv, "[[", numeric(1), "loss"),
                        exact_benchmark = vapply(cv, "[[", numeric(1), "benchmark"))
    best <- which.min(curve$summed_oos_KL)
    alpha <- alpha_grid[best]
    M <- fits(D, C, "full")
    S <- .gbo_scores(M, p, N, alpha)
    full <- .gbo_sample(S, 0L, alpha, task, backend, full = TRUE)
    ref <- stable_forest_reference_v1(S)
    modal_parents <- full$pooled$parents[full$pooled$modal_index, ]
    modal_T <- .gbo_parent_T(modal_parents)
    mean_T <- full$pooled$posterior_mean_T
    diagnostics <- do.call(rbind, lapply(cv, "[[", "diagnostics"))
    gates <- c(cv_edge_error = max(diagnostics$mean_T_error),
               cv_batch_range = max(diagnostics$run_range),
               cv_curve_error = max(abs(curve$summed_oos_KL-curve$exact_benchmark)),
               selection_regret = curve$exact_benchmark[best] - min(curve$exact_benchmark),
               full_edge_error = max(abs(mean_T-ref$posterior_mean_T)),
               full_chain_range = full$diagnostics$chain_mean_T_max_range)
    if (!is.null(saved_em_dir))
        stopifnot(identical(source_checksum, unname(tools::md5sum(
            file.path(saved_em_dir, "generated_data.rds")))))
    result <- list(selected_alpha = alpha, fold_id = fold_id, curve = curve,
                   modal_T = modal_T, modal_parents = modal_parents,
                   posterior_mean_T = mean_T, root_probability = 1-colSums(mean_T),
                   recovery = if (!is.null(truth)) .gbtree_recovery(modal_T, truth),
                   diagnostics = diagnostics, numerical_errors = gates,
                   numerical_ok = all(gates <= c(.02, .04, .1, .1, .02, .04)),
                   full_draws = full, full_score = S, full_models = M,
                   used_saved_em = !is.null(saved_em_dir), work_dir = work_dir)
    .gbo_atomic(result, file.path(work_dir, "result.rds"))
    result
}
