# Marginal likelihood of a Gaussian fit, with the random effects integrated
# out: y ~ N(X b, Z G Z' + R). MCMCglmm's own DIC conditions on the random
# effects, which favours richer random-effect structures. Computed through
# the mixed model equations (Henderson):
#   log|V| = log|R| + log|G| + log|C|,  C = Z' R^-1 Z + G^-1
#   r' V^-1 r = r' R^-1 r - r' R^-1 Z C^-1 Z' R^-1 r

# The pieces of the model that do not change between posterior draws.
marginal_parts <- function(fit) {
  model <- fit$model
  if (!all(fit$family == "gaussian")) {
    stop("The marginal DIC needs Gaussian traits only.", call. = FALSE)
  }
  y <- as.vector(as.matrix(fit$model_data[fit$traits]))
  if (anyNA(y)) {
    stop("The marginal DIC needs complete trait values.", call. = FALSE)
  }
  Z <- methods::as(model$Z, "CsparseMatrix")
  column_names <- colnames(Z)
  levels_per_term <- model$Random$nrl
  columns_per_level <- model$Random$nfl
  random_structures <- fit$structures[fit$structures$variable != "units", ]
  start <- 0
  Ainv <- vector("list", length(levels_per_term))
  for (j in seq_along(levels_per_term)) {
    columns <- start + seq_len(levels_per_term[j])
    variable <- random_structures$variable[j]
    # Column names are "<variable>.<level>", or "<coefficient>.<variable>.
    # <level>" for random regression terms.
    levels <- sub(paste0("^(.*?\\.)?", variable, "\\."), "",
                  column_names[columns])
    inverse <- model$ginverse[[variable]]
    Ainv[[j]] <- if (is.null(inverse)) {
      Matrix::Diagonal(levels_per_term[j])
    } else {
      inverse[match(levels, rownames(inverse)), match(levels, rownames(inverse))]
    }
    start <- start + levels_per_term[j] * columns_per_level[j]
  }
  logdet_Ainv <- vapply(Ainv, function(A) {
    as.numeric(Matrix::determinant(A, logarithm = TRUE)$modulus)
  }, numeric(1))
  list(y = y, X = methods::as(model$X, "CsparseMatrix"), Z = Z,
       ZR = methods::as(model$ZR, "CsparseMatrix"), Ainv = Ainv,
       logdet_Ainv = logdet_Ainv, levels_per_term = levels_per_term,
       residual_levels = model$Residual$nrl)
}

# -2 log-likelihood at fixed effects `b` and covariance matrices `V` (as
# draw_covariances() gives them: random terms, then residual structures).
marginal_deviance <- function(parts, b, V) {
  n_terms <- length(parts$levels_per_term)
  Ginv <- Matrix::bdiag(lapply(seq_len(n_terms), function(j) {
    kronecker(methods::as(solve(V[[j]]), "CsparseMatrix"), parts$Ainv[[j]])
  }))
  logdet_G <- sum(vapply(seq_len(n_terms), function(j) {
    parts$levels_per_term[j] * as.numeric(determinant(V[[j]])$modulus) -
      nrow(V[[j]]) * parts$logdet_Ainv[j]
  }, numeric(1)))
  residual <- V[n_terms + seq_along(parts$residual_levels)]
  Sinv <- Matrix::bdiag(lapply(seq_along(residual), function(j) {
    kronecker(methods::as(solve(residual[[j]]), "CsparseMatrix"),
              Matrix::Diagonal(parts$residual_levels[j]))
  }))
  logdet_R <- sum(vapply(seq_along(residual), function(j) {
    parts$residual_levels[j] * as.numeric(determinant(residual[[j]])$modulus)
  }, numeric(1)))
  Rinv <- parts$ZR %*% Sinv %*% Matrix::t(parts$ZR)
  r <- parts$y - as.numeric(parts$X %*% b)
  Rinv_r <- as.numeric(Rinv %*% r)
  C <- Matrix::forceSymmetric(Matrix::crossprod(parts$Z, Rinv %*% parts$Z) +
                                Ginv)
  cholesky <- Matrix::Cholesky(C, LDL = FALSE)
  logdet_C <- 2 * sum(log(Matrix::diag(methods::as(cholesky,
                                                     "CsparseMatrix"))))
  Zt_Rinv_r <- as.numeric(Matrix::crossprod(parts$Z, Rinv_r))
  quadratic <- sum(r * Rinv_r) -
    sum(Zt_Rinv_r * as.numeric(Matrix::solve(cholesky, Zt_Rinv_r)))
  length(r) * log(2 * pi) + logdet_R + logdet_G + logdet_C + quadratic
}

# DIC with the random effects integrated out, from `n_draws` posterior
# draws: mean deviance plus pD, with pD = mean deviance minus the deviance
# at the posterior means.
marginal_dic <- function(fit, n_draws = 100) {
  model <- fit$model
  parts <- marginal_parts(fit)
  n_fixed <- ncol(parts$X)
  n_samples <- nrow(model$VCV)
  draws <- unique(round(seq(1, n_samples, length.out = min(n_draws,
                                                           n_samples))))
  covariances <- function(s) draw_covariances(model, s, fit$structures)
  deviances <- vapply(draws, function(s) {
    marginal_deviance(parts, model$Sol[s, seq_len(n_fixed)], covariances(s))
  }, numeric(1))
  mean_V <- Reduce(function(a, b) Map(`+`, a, b), lapply(draws, covariances))
  mean_V <- lapply(mean_V, `/`, length(draws))
  mean_b <- colMeans(model$Sol[draws, seq_len(n_fixed), drop = FALSE])
  pD <- mean(deviances) - marginal_deviance(parts, mean_b, mean_V)
  c(DIC = mean(deviances) + pD, pD = pD)
}
