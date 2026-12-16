# Log density of a zero-mean multivariate normal, written out directly.
mvtnorm_density <- function(r, covariance) {
  U <- chol(covariance)
  z <- backsolve(U, r, transpose = TRUE)
  -0.5 * (length(r) * log(2 * pi) + 2 * sum(log(diag(U))) + sum(z^2))
}
