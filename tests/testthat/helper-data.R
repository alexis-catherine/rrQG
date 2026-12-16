# Small simulated data sets shared by the tests. Chains are very short:
# the tests check structure and bookkeeping, not estimates.
small_pedigree <- function(seed = 1) {
  withr::with_seed(seed, simulate_pedigree(n_gen = 2, n_per_gen = 80,
                                           n_sires = 8))
}

small_records <- function(pedigree, seed = 1, ...) {
  withr::with_seed(seed, simulate_rr(pedigree, n_records = 3, ages = 1:5,
                                     ...))
}

quick_fit <- function(...) {
  withr::with_seed(1, fit_rr_animal(..., nitt = 600, burnin = 100,
                                    thin = 10, progress = FALSE))
}
