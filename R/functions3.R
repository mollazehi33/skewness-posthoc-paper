# =============================================================
# R/functions3.R
# Helpers for the second-order analysis:
#   (1) kurtosis of each family
#   (2) the second-order (n^-1) Edgeworth expansion of the Welch
#       statistic from Xu, Cui & Gupta (2009, Theorem 2, Eq. 9 and 14)
#   (3) Xu's corrected Welch statistic h(Tw) (Xu et al., 2009, Eq. 20),
#       used as a competitor method
#   (4) one simulation cell that records several alpha levels at once
#
# Load order:
#   source("R/functions.R"); source("R/functions2.R"); source("R/functions3.R")
# =============================================================

# ---- 1. Excess kurtosis (fourth cumulant / sd^4) of each family ----
dist_kurt <- function(dist) {
  p <- dist$par
  switch(dist$family,
    normal    = 0,
    lognormal = exp(4 * p^2) + 2 * exp(3 * p^2) + 3 * exp(2 * p^2) - 6,
    gamma     = 6 / p,
    chisq     = 12 / p,
    stop("Unknown family: ", dist$family)
  )
}

# ---- 2. Xu et al. (2009) coefficients for the Welch statistic ------
# Group i plays the role of X1 and group j of X2; T = (mean_i - mean_j)/SE.
# g = skewness, k = excess kurtosis. Works element-wise on vectors,
# so it can also be used with estimated values (see xu_h_stats).
xu_coefs <- function(n_i, n_j, sd_i, sd_j, g_i, g_j, k_i = 0, k_j = 0) {
  n   <- n_i + n_j
  r1  <- sqrt(n_i / n); r2 <- sqrt(n_j / n)
  S   <- sqrt(sd_i^2 + sd_j^2)
  l1  <- sd_i / S;      l2 <- sd_j / S
  den <- l1^2 * r2^2 + l2^2 * r1^2
  d1  <- r2 * l1 / sqrt(den)
  d2  <- r1 * l2 / sqrt(den)
  d3  <- r2^2 * l1^2 / (r1 * den)
  d4  <- r1^2 * l2^2 / (r2 * den)
  A   <- d1^2 + d2^2                       # equals 1 for the Welch statistic

  a1 <- g_i * (d1^3 / (6 * r1) - 0.5 * d1 * d3 * A) +
        g_j * (-d2^3 / (6 * r2) + 0.5 * d2 * d4 * A)
  a2 <- g_j * 0.5 * d2 * d4 - g_i * 0.5 * d1 * d3
  b1 <- a1^2 / 2
  b2 <- k_i * (-0.25 * d1^2 * d3 / r1 * A + A^2 * d3^2 / 8 + d1^4 / (24 * r1^2)) +
        k_j * (-0.25 * d2^2 * d4 / r2 * A + A^2 * d4^2 / 8 + d2^4 / (24 * r2^2)) +
        g_i^2 * (-d1^4 * d3 / (3 * r1) + d1^2 * d3^2 * A) +
        g_j^2 * (-d2^4 * d4 / (3 * r2) + d2^2 * d4^2 * A) +
        g_i * g_j * (d1 * d2 * (d2^2 * d3 / r2 + d1^2 * d4 / r1) / 3 -
                     2 * d1 * d2 * d3 * d4 * A) +
        A^2 * (d3^2 + d4^2) / 4
  b3 <- k_i * (-0.5 * d1^2 * d3 / r1 + 0.5 * A * d3^2) +
        k_j * (-0.5 * d2^2 * d4 / r2 + 0.5 * A * d4^2) +
        (g_i * d1 * d3 - g_j * d2 * d4)^2 + A * (d3^2 + d4^2)
  list(n = n, a1 = a1, a2 = a2, b1 = b1, b2 = b2, b3 = b3)
}

# P(T <= x) from the expansion; order = 1 (first order) or 2 (Xu, n^-1)
xu_cdf <- function(x, co, order = 2) {
  H1 <- x; H2 <- x^2 - 1; H3 <- x^3 - 3 * x; H5 <- x^5 - 10 * x^3 + 15 * x
  p1 <- -co$a1 * H2 - co$a2
  p2 <- -co$b1 * H5 - co$b2 * H3 - co$b3 * H1
  out <- pnorm(x) + co$n^(-1 / 2) * p1 * dnorm(x)
  if (order >= 2) out <- out + co$n^(-1) * p2 * dnorm(x)
  out
}

# Predicted one-sided rates with the normal critical value z_(1-alpha)
xu_pred_one_sided <- function(co, alpha, order = 2) {
  z <- qnorm(1 - alpha)
  c(upper = 1 - xu_cdf(z, co, order), lower = xu_cdf(-z, co, order))
}

# ---- 3. Xu's corrected Welch statistic h(Tw), compared with z -------
# h(T) = T + n^-1/2 (-a1 (T^2 - 1) - a2) + n^-1 a1^2 T^3 / 3,
# with a1, a2 estimated from the sample sds and skewness
# (skewness estimator as in Xu et al., 2009, step S2).
xu_h_stats <- function(X, Y) {
  n_i <- ncol(X); n_j <- ncol(Y)
  mx  <- rowMeans(X); my <- rowMeans(Y)
  cx  <- X - mx;      cy <- Y - my
  s2x <- rowSums(cx^2) / (n_i - 1)
  s2y <- rowSums(cy^2) / (n_j - 1)
  g_x <- rowMeans(cx^3) / s2x^1.5
  g_y <- rowMeans(cy^3) / s2y^1.5
  Tst <- (mx - my) / sqrt(s2x / n_i + s2y / n_j)
  co  <- xu_coefs(n_i, n_j, sqrt(s2x), sqrt(s2y), g_x, g_y)
  Tst + co$n^(-1 / 2) * (-co$a1 * (Tst^2 - 1) - co$a2) + co$n^(-1) * co$a1^2 * Tst^3 / 3
}

# ---- 4. One cell, several alpha levels, three methods ---------------
#   welch_t : Welch T with t critical value, estimated df (as in practice)
#   welch_z : the same T with the normal critical value (as in the theory)
#   xu_h    : Xu's corrected statistic with the normal critical value
# Two-sided rates at level 2*alpha are upper + lower at level alpha.
sim_cell_multi <- function(n_i, n_j, sd_i, sd_j = 1, dist_i, dist_j = dist_i,
                           B = 1e5, alphas = c(0.01, 0.025, 0.05),
                           chunk = 1e5, with_xu_h = TRUE) {
  meth <- c("welch_t", "welch_z", "xu_h")
  na   <- length(alphas)
  up   <- matrix(0, 3, na, dimnames = list(meth, NULL)); lo <- up
  zc   <- qnorm(1 - alphas)
  done <- 0
  while (done < B) {
    bb <- min(chunk, B - done)
    X  <- r_centered(bb, n_i, sd_i, dist_i)
    Y  <- r_centered(bb, n_j, sd_j, dist_j)
    w  <- welch_stats(X, Y)
    h  <- if (with_xu_h) xu_h_stats(X, Y) else rep(NA_real_, bb)
    for (a in seq_len(na)) {
      tc <- qt(1 - alphas[a], w$df)
      up["welch_t", a] <- up["welch_t", a] + sum(w$T >  tc)
      lo["welch_t", a] <- lo["welch_t", a] + sum(w$T < -tc)
      up["welch_z", a] <- up["welch_z", a] + sum(w$T >  zc[a])
      lo["welch_z", a] <- lo["welch_z", a] + sum(w$T < -zc[a])
      up["xu_h", a]    <- up["xu_h", a]    + sum(h >  zc[a], na.rm = TRUE)
      lo["xu_h", a]    <- lo["xu_h", a]    + sum(h < -zc[a], na.rm = TRUE)
    }
    done <- done + bb
  }

  g_i <- dist_skew(dist_i); g_j <- dist_skew(dist_j)
  k_i <- dist_kurt(dist_i); k_j <- dist_kurt(dist_j)
  gD  <- gamma_D(n_i, n_j, sd_i, sd_j, g_i, g_j)
  co  <- xu_coefs(n_i, n_j, sd_i, sd_j, g_i, g_j, k_i, k_j)

  rows <- list()
  for (a in seq_len(na)) {
    p1 <- predicted_one_sided(gD, alphas[a])          # first order
    p2 <- xu_pred_one_sided(co, alphas[a], order = 2) # second order (Xu)
    for (m in meth) {
      if (m == "xu_h" && !with_xu_h) next
      pu <- up[m, a] / B; pl <- lo[m, a] / B
      rows[[length(rows) + 1]] <- data.frame(
        n_i = n_i, n_j = n_j, sd_ratio = sd_i / sd_j,
        dist_i = paste0(dist_i$family, "_", dist_i$par),
        dist_j = paste0(dist_j$family, "_", dist_j$par),
        skew_i = g_i, skew_j = g_j, gamma_D = gD,
        alpha = alphas[a], method = m,
        upper = pu, lower = pl,
        gap = pu - pl, se_gap = sqrt((pu + pl - (pu - pl)^2) / B),
        offset = (pu + pl) / 2 - alphas[a],
        se_offset = sqrt(((pu + pl) - (pu + pl)^2) / B) / 2,
        pred1_upper = unname(p1["upper"]), pred1_lower = unname(p1["lower"]),
        pred2_upper = unname(p2["upper"]), pred2_lower = unname(p2["lower"]),
        B = B
      )
    }
  }
  do.call(rbind, rows)
}
