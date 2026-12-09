# =============================================================
# R/dir_predict.R
# Leading first-order directional imbalance for a family of pairwise
# Welch comparisons (Appendix C, Equations C.67-C.71, written for
# general skewness weights, pair-specific critical values and any
# family of oriented pairs).
#
#   Delta = P(any T_ij > c_ij) - P(any T_ij < -c_ij)
#         = -2 * sum over faces of p_ij * E[ P_ij(x) 1{other bounds hold} | x_i - x_j = l_ij ]
#
# Orientation: row (i, j) of `pairs` means T = (mean_i - mean_j) / SE.
# Inputs are POPULATION values: group sizes, SDs and standardized skewness.
# The face expectations are computed by Monte Carlo over the Gaussian face
# (R draws per face); mc_se is the resulting Monte Carlo standard error.
# =============================================================

predict_dir <- function(ns, sds, gams, pairs, crit, R = 4e5, seed = 1) {
  set.seed(seed)
  pairs <- matrix(pairs, ncol = 2)
  k  <- length(ns)
  b  <- sds^2 / ns                     # variances of the group means
  tg <- gams * sds^3 / ns^2            # third cumulants of the group means
  P  <- nrow(pairs)
  crit <- rep_len(crit, P)
  ell  <- crit * sqrt(b[pairs[, 1]] + b[pairs[, 2]])
  tot <- 0; se2 <- 0
  for (q in seq_len(P)) {
    i <- pairs[q, 1]; j <- pairs[q, 2]; B <- b[i] + b[j]
    x <- matrix(rnorm(R * k), R, k) * rep(sqrt(b), each = R)
    adj <- (ell[q] - (x[, i] - x[, j])) / B          # condition on x_i - x_j = l_ij
    x[, i] <- x[, i] + b[i] * adj
    x[, j] <- x[, j] - b[j] * adj
    Fq <- rep(TRUE, R)
    for (q2 in seq_len(P)) if (q2 != q)
      Fq <- Fq & (x[, pairs[q2, 1]] - x[, pairs[q2, 2]] <= ell[q2])
    ri <- x[, i] / b[i]; rj <- x[, j] / b[j]
    Pq <- -(tg[i] * (ri^2 - 1 / b[i]) - tg[j] * (rj^2 - 1 / b[j])) / 6 +
          ell[q] / (2 * B) * (tg[i] * ri + tg[j] * rj)
    v  <- dnorm(crit[q]) / sqrt(B) * Pq * Fq
    tot <- tot + mean(v); se2 <- se2 + var(v) / R
  }
  c(pred = -2 * tot, mc_se = 2 * sqrt(se2))
}

# Welch-Satterthwaite df at the population variances
pop_df <- function(ns, sds, i, j) {
  bi <- sds[i]^2 / ns[i]; bj <- sds[j]^2 / ns[j]
  (bi + bj)^2 / (bi^2 / (ns[i] - 1) + bj^2 / (ns[j] - 1))
}

# Checks against the closed forms in Appendices B and D
check_dir_predict <- function(R = 1e6) {
  cat("Checks of predict_dir against closed forms (should agree to about 2 MC SE):\n")
  ap <- t(combn(3, 2))
  r1 <- predict_dir(c(20, 20, 20), c(1, 1, 2), c(2, 2, 0.25), ap, 1.96, R)
  cat(sprintf("  Proposition 2.3 counterexample, N = 20: %.6f (MC SE %.6f), Eq. C.79: %.6f\n",
              r1[1], r1[2], -0.006668080318 / sqrt(20)))
  r2 <- predict_dir(c(20, 20, 20), c(1, 1, 1), c(2, 2, 2), rbind(c(1, 2), c(1, 3)), 1.96, R)
  cat(sprintf("  Balanced many-to-one, m = 2:            %.6f (MC SE %.6f), Table C1: 0.002932\n",
              r2[1], r2[2]))
  ns <- c(15, 30); sds <- c(2, 1); g <- c(1.5, 0.8); cc <- 1.645
  r3 <- predict_dir(ns, sds, g, rbind(c(1, 2)), cc, R)
  W  <- sum(sds^2 / ns); gD <- (g[1] * sds[1]^3 / ns[1]^2 - g[2] * sds[2]^3 / ns[2]^2) / W^1.5
  cat(sprintf("  Single pair:                            %.6f (MC SE %.6f), Appendix B: %.6f\n",
              r3[1], r3[2], -(gD / 3) * (2 * cc^2 + 1) * dnorm(cc)))
}
