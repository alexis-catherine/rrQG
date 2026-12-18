# Marginal likelihood of a Gaussian fit, with the random effects integrated
# out: y ~ N(X b, Z G Z' + R). MCMCglmm's own DIC conditions on the random
# effects, which favours richer random-effect structures. Computed through
# the mixed model equations (Henderson):
#   log|V| = log|R| + log|G| + log|C|,  C = Z' R^-1 Z + G^-1
#   r' V^-1 r = r' R^-1 r - r' R^-1 Z C^-1 Z' R^-1 r

#
# For a single Poisson or threshold trait there is no closed form, and the
# random effects u are integrated out by a Laplace approximation instead
# (see laplace_deviance()).

# The pieces of the model that do not change between posterior draws.
marginal_parts <- function(fit) {
  model <- fit$model
  family <- unique(fit$family)
  if (length(family) > 1 || (family != "gaussian" && length(fit$traits) > 1)) {
    stop("The marginal DIC needs Gaussian traits, or a single Poisson or ",
         "threshold trait.", call. = FALSE)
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
  list(family = family, y = y, X = methods::as(model$X, "CsparseMatrix"),
       Z = Z,
       ZR = methods::as(model$ZR, "CsparseMatrix"), Ainv = Ainv,
       logdet_Ainv = logdet_Ainv, levels_per_term = levels_per_term,
       residual_levels = model$Residual$nrl)
}

# -2 log-likelihood at fixed effects `b` and covariance matrices `V` (as
# draw_covariances() gives them: random terms, then residual structures).
marginal_deviance <- function(parts, b, V) {
  if (parts$family != "gaussian") return(laplace_deviance(parts, b, V))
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
    as.numeric(marginal_deviance(parts, model$Sol[s, seq_len(n_fixed)],
                                 covariances(s)))
  }, numeric(1))
  mean_V <- Reduce(function(a, b) Map(`+`, a, b), lapply(draws, covariances))
  mean_V <- lapply(mean_V, `/`, length(draws))
  mean_b <- colMeans(model$Sol[draws, seq_len(n_fixed), drop = FALSE])
  pD <- mean(deviances) - as.numeric(marginal_deviance(parts, mean_b, mean_V))
  c(DIC = mean(deviances) + pD, pD = pD)
}

# Precision matrix of all random effects, G^-1 (sparse), and log|G|.
random_precision <- function(parts, V) {
  n_terms <- length(parts$levels_per_term)
  Ginv <- Matrix::bdiag(lapply(seq_len(n_terms), function(j) {
    kronecker(methods::as(solve(V[[j]]), "CsparseMatrix"), parts$Ainv[[j]])
  }))
  logdet_G <- sum(vapply(seq_len(n_terms), function(j) {
    parts$levels_per_term[j] * as.numeric(determinant(V[[j]])$modulus) -
      nrow(V[[j]]) * parts$logdet_Ainv[j]
  }, numeric(1)))
  list(Ginv = Ginv, logdet_G = logdet_G)
}

# Residual (latent) variance of each record, for a single trait.
record_residual_variances <- function(parts, V) {
  n_terms <- length(parts$levels_per_term)
  residual <- unlist(V[n_terms + seq_along(parts$residual_levels)])
  per_column <- rep(residual, parts$residual_levels)
  as.numeric(parts$ZR %*% per_column)
}

# -2 log-likelihood of a single Poisson or threshold trait with the random
# effects u integrated out by a Laplace approximation:
#   log p(y) ~ l(u_hat) - u_hat' G^-1 u_hat / 2 - (log|G| + log|H|) / 2,
# with u_hat the mode and H = Z' W Z + G^-1 the curvature there. The
# record-level residual is integrated exactly (threshold) or by
# Gauss-Hermite quadrature (Poisson), so only u is approximated.
laplace_deviance <- function(parts, b, V, max_iterations = 50) {
  precision <- random_precision(parts, V)
  Ginv <- precision$Ginv
  sigma <- sqrt(record_residual_variances(parts, V))
  fixed_part <- as.numeric(parts$X %*% b)
  record_loglik <- if (parts$family == "poisson") poisson_lognormal else
    threshold_probit
  Z <- parts$Z

  # Newton steps to the mode of u, halving a step that lowers the target.
  u <- numeric(ncol(Z))
  target <- function(u, l) sum(l$value) - sum(u * as.numeric(Ginv %*% u)) / 2
  l <- record_loglik(parts$y, fixed_part, sigma)
  current <- target(u, l)
  for (iteration in seq_len(max_iterations)) {
    gradient <- as.numeric(Matrix::crossprod(Z, l$first)) -
      as.numeric(Ginv %*% u)
    H <- Matrix::forceSymmetric(
      Matrix::crossprod(Z, Matrix::Diagonal(x = curvature_weights(l)) %*% Z) + Ginv)
    step <- as.numeric(Matrix::solve(H, gradient))
    for (halving in 0:20) {
      proposal <- u + step / 2^halving
      l_new <- record_loglik(parts$y, fixed_part +
                               as.numeric(Z %*% proposal), sigma)
      new_value <- target(proposal, l_new)
      if (is.finite(new_value) && new_value >= current - 1e-10) break
    }
    converged <- abs(new_value - current) < 1e-8
    u <- proposal
    l <- l_new
    current <- new_value
    if (converged) break
  }
  H <- Matrix::forceSymmetric(
    Matrix::crossprod(Z, Matrix::Diagonal(x = curvature_weights(l)) %*% Z) + Ginv)
  cholesky <- Matrix::Cholesky(H, LDL = FALSE)
  logdet_H <- 2 * sum(log(Matrix::diag(methods::as(cholesky,
                                                     "CsparseMatrix"))))
  deviance <- -2 * (current - (precision$logdet_G + logdet_H) / 2)
  structure(deviance, mode = u, curvature = H)
}

# Log-likelihood of each threshold (0/1) record given its latent mean m and
# residual sd: P(y = 1) = pnorm(m / sigma). With first and second
# derivatives in m.
threshold_probit <- function(y, m, sigma) {
  sign <- ifelse(y > 0, 1, -1)
  x <- sign * m / sigma
  log_p <- stats::pnorm(x, log.p = TRUE)
  ratio <- exp(stats::dnorm(x, log = TRUE) - log_p)  # Mills ratio
  list(value = log_p, first = sign * ratio / sigma,
       second = -ratio * (x + ratio) / sigma^2)
}

# Log-likelihood of each Poisson record given its latent mean m (fixed and
# random effects) and residual sd: the Poisson probability averaged over
# the normal residual, by adaptive Gauss-Hermite quadrature (nodes centred
# on the peak of each record's integrand). With first and second
# derivatives in m.
poisson_lognormal <- function(y, m, sigma, n_nodes = 20) {
  rule <- gauss_hermite(n_nodes)
  variance <- sigma^2
  # Peak of log Poisson(y | exp(eta)) + log N(eta; m, sigma^2), by Newton.
  peak <- ifelse(y > 0, (log(y) * variance + m) / (1 + variance), m)
  for (iteration in 1:30) {
    slope <- y - exp(peak) - (peak - m) / variance
    curve <- -exp(peak) - 1 / variance
    peak <- peak - slope / curve
  }
  spread <- 1 / sqrt(exp(peak) + 1 / variance)
  # One column per node: latent value and log of weight x integrand.
  eta <- peak + outer(sqrt(2) * spread, rule$nodes)
  log_terms <- stats::dpois(y, exp(eta), log = TRUE) +
    stats::dnorm(eta, m, sigma, log = TRUE) +
    log(sqrt(2) * spread) +
    matrix(log(rule$weights) + rule$nodes^2, length(y), n_nodes, byrow = TRUE)
  biggest <- apply(log_terms, 1, max)
  terms <- exp(log_terms - biggest)
  total <- rowSums(terms)
  share <- terms / total
  # d/dm log N(eta; m, sigma^2) = (eta - m) / sigma^2, averaged over the
  # residual given y; the second derivative adds its variance.
  pull <- (eta - m) / variance
  first <- rowSums(share * pull)
  second <- rowSums(share * pull^2) - first^2 - 1 / variance
  list(value = biggest + log(total), first = first, second = second)
}

# Nodes and weights of n-point Gauss-Hermite quadrature (weight exp(-x^2)),
# by the Golub-Welsch eigenvalue method.
gauss_hermite <- function(n) {
  off_diagonal <- sqrt(seq_len(n - 1) / 2)
  J <- matrix(0, n, n)
  J[cbind(1:(n - 1), 2:n)] <- off_diagonal
  J[cbind(2:n, 1:(n - 1))] <- off_diagonal
  e <- eigen(J, symmetric = TRUE)
  ordering <- order(e$values)
  list(nodes = e$values[ordering],
       weights = sqrt(pi) * e$vectors[1, ordering]^2)
}

# Weights -l'' of the records in the curvature. They are positive in theory
# (both likelihoods are log-concave in m); the floor guards against
# rounding in the quadrature.
curvature_weights <- function(l) pmax(-l$second, 1e-10)
