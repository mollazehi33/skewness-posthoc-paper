# =============================================================
# R/gaussian_limit.R
# Gaussian limit of the two-sided familywise error of the Games-Howell
# procedure: the probability that some |Z_ij| exceeds the limiting
# threshold qtukey(1 - alpha, k, Inf) / sqrt(2), where the Z_ij are the
# pairwise differences of independent normal group means with variances
# sigma_g^2 / n_g, each standardized by its own standard deviation.
#
# This is the benchmark to which Proposition 2.1 relates the familywise
# error. It equals alpha only when the threshold is calibrated to the
# correlations of the design (as with equal variances and equal sizes);
# otherwise it can differ from alpha. Example: k = 3, equal sizes,
# sigma = (1, 2, 4), alpha = 0.05 gives 0.0462.
#
# Computed by simulation of the normal limit (B draws in chunks); the
# result depends on the design only through sigma_g^2 / n_g.
# =============================================================

games_howell_limit <- function(alpha, k) {
  q <- tryCatch(qtukey(1 - alpha, nmeans = k, df = Inf),
                error = function(e) NA_real_)
  if (!is.finite(q)) q <- qtukey(1 - alpha, nmeans = k, df = 1e6)
  q / sqrt(2)
}

gaussian_fwe <- function(ns, sds, alpha = 0.05, B = 4e6, chunk = 5e5, seed = 1) {
  set.seed(seed)
  k     <- length(ns)
  v     <- sds^2 / ns                        # variances of the group means
  pairs <- t(combn(k, 2))
  cval  <- games_howell_limit(alpha, k)
  hits  <- 0; done <- 0
  while (done < B) {
    bb <- min(chunk, B - done)
    X  <- matrix(rnorm(bb * k), bb, k) * rep(sqrt(v), each = bb)
    mx <- rep(0, bb)
    for (p in seq_len(nrow(pairs))) {
      i <- pairs[p, 1]; j <- pairs[p, 2]
      mx <- pmax(mx, abs(X[, i] - X[, j]) / sqrt(v[i] + v[j]))
    }
    hits <- hits + sum(mx > cval)
    done <- done + bb
  }
  p <- hits / B
  c(fwe = p, mc_se = sqrt(p * (1 - p) / B))
}

# Gaussian familywise error at given pair-specific thresholds `crit`
# (one per pair, in the order of t(combn(k, 2))), for example the fixed
# Games-Howell thresholds at the population df. This is the benchmark of
# Proposition 2.1 for the fixed-threshold simulation.
gaussian_fwe_crit <- function(ns, sds, crit, B = 4e6, chunk = 5e5, seed = 1) {
  set.seed(seed)
  k     <- length(ns)
  v     <- sds^2 / ns
  pairs <- t(combn(k, 2))
  crit  <- rep_len(crit, nrow(pairs))
  hits  <- 0; done <- 0
  while (done < B) {
    bb  <- min(chunk, B - done)
    X   <- matrix(rnorm(bb * k), bb, k) * rep(sqrt(v), each = bb)
    hit <- rep(FALSE, bb)
    for (p in seq_len(nrow(pairs))) {
      i <- pairs[p, 1]; j <- pairs[p, 2]
      hit <- hit | (abs(X[, i] - X[, j]) / sqrt(v[i] + v[j]) > crit[p])
    }
    hits <- hits + sum(hit)
    done <- done + bb
  }
  p <- hits / B
  c(fwe = p, mc_se = sqrt(p * (1 - p) / B))
}

# Check against the value computed by numerical integration
check_gaussian_fwe <- function() {
  r <- gaussian_fwe(c(20, 20, 20), c(1, 2, 4), 0.05)
  cat(sprintf("Gaussian limit, k = 3, sigma = (1, 2, 4), equal n: %.5f (MC SE %.5f); integral: 0.04618\n",
              r[["fwe"]], r[["mc_se"]]))
  r0 <- gaussian_fwe(c(20, 20, 20), c(1, 1, 1), 0.05)
  cat(sprintf("Gaussian limit, identical groups:                   %.5f (MC SE %.5f); exact: 0.05000\n",
              r0[["fwe"]], r0[["mc_se"]]))
}
