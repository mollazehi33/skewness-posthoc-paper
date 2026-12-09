# =============================================================
# R/functions.R
# Helper functions: skewness, unequal variances and
# the one-sided error of the Welch / Games-Howell comparison.
# Load with:  source("R/functions.R")
# =============================================================

# ---- 1. Data generator: lognormal with a common shape ----------
# Returns a B x n matrix. Each row is one simulated sample.
# The data are centred and scaled so that:
#   mean = 0 (so the null hypothesis mu_i = mu_j is true),
#   standard deviation = sd,
#   skewness = lognormal_skewness(s), the same for every group.
r_centered_lognormal <- function(B, n, sd, s = 0.5) {
  m   <- exp(s^2 / 2)                         # mean of lognormal(0, s)
  sd0 <- sqrt((exp(s^2) - 1) * exp(s^2))      # sd of lognormal(0, s)
  L   <- matrix(rlnorm(B * n, meanlog = 0, sdlog = s), nrow = B, ncol = n)
  sd * (L - m) / sd0
}

# Population skewness of a lognormal(0, s)
lognormal_skewness <- function(s) {
  (exp(s^2) + 2) * sqrt(exp(s^2) - 1)
}

# ---- 2. Pairwise skewness parameter gamma_D (Lemma 1) ----------
# gamma_D = (mu3_i / n_i^2 - mu3_j / n_j^2) / (sd_i^2/n_i + sd_j^2/n_j)^(3/2)
# with mu3 = gamma * sd^3.
gamma_D <- function(n_i, n_j, sd_i, sd_j, gamma_i, gamma_j = gamma_i) {
  num <- gamma_i * sd_i^3 / n_i^2 - gamma_j * sd_j^3 / n_j^2
  den <- (sd_i^2 / n_i + sd_j^2 / n_j)^(3 / 2)
  num / den
}

# ---- 3. Predicted one-sided error (Theorem 1, first order) -----
# Upper tail:  P(T >  z) = alpha - (gamma_D/6)(2z^2+1) phi(z)
# Lower tail:  P(T < -z) = alpha + (gamma_D/6)(2z^2+1) phi(z)
predicted_one_sided <- function(gD, alpha = 0.05) {
  z    <- qnorm(1 - alpha)
  corr <- gD / 6 * (2 * z^2 + 1) * dnorm(z)
  c(upper = alpha - corr, lower = alpha + corr)
}

# ---- 4. Robustness curve (same shape in both groups) -----------
# gamma_D = 0  exactly when  sd_i / sd_j = (n_i / n_j)^(2/3)
curve_sd_ratio <- function(n_i, n_j) (n_i / n_j)^(2 / 3)

# ---- 5. Vectorised Welch statistic for B simulated pairs -------
# X: B x n_i matrix, Y: B x n_j matrix (one row = one replicate).
welch_stats <- function(X, Y) {
  n_i <- ncol(X); n_j <- ncol(Y)
  mx  <- rowMeans(X); my <- rowMeans(Y)
  vi  <- rowSums((X - mx)^2) / (n_i - 1) / n_i   # s_i^2 / n_i
  vj  <- rowSums((Y - my)^2) / (n_j - 1) / n_j   # s_j^2 / n_j
  Tst <- (mx - my) / sqrt(vi + vj)
  df  <- (vi + vj)^2 / (vi^2 / (n_i - 1) + vj^2 / (n_j - 1))  # Welch df
  list(T = Tst, df = df)
}

# ---- 6. One simulation cell --------------------------------------
# Simulates B replicates for one design and returns observed and
# predicted error rates.
sim_cell <- function(n_i, n_j, sd_i, sd_j = 1, s = 0.5,
                     B = 1e5, alpha = 0.05) {
  X  <- r_centered_lognormal(B, n_i, sd_i, s)
  Y  <- r_centered_lognormal(B, n_j, sd_j, s)
  w  <- welch_stats(X, Y)
  t1 <- qt(1 - alpha, w$df)          # one-sided Welch critical value
  t2 <- qt(1 - alpha / 2, w$df)      # two-sided Welch critical value

  g  <- lognormal_skewness(s)
  gD <- gamma_D(n_i, n_j, sd_i, sd_j, g)
  pr <- predicted_one_sided(gD, alpha)

  data.frame(
    n_i = n_i, n_j = n_j, sd_ratio = sd_i / sd_j, skewness = g,
    gamma_D       = gD,
    upper_sim     = mean(w$T >  t1),
    upper_pred    = unname(pr["upper"]),
    lower_sim     = mean(w$T < -t1),
    lower_pred    = unname(pr["lower"]),
    two_sided_sim = mean(abs(w$T) > t2)
  )
}
