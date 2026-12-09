# =============================================================
# R/functions2.R
# Extra helpers for checks 2 and 3: more distributions, different
# shapes per group, and memory-safe simulation in chunks.
# Needs R/functions.R to be loaded first:
#   source("R/functions.R"); source("R/functions2.R")
# =============================================================

# A distribution is described by a small list, for example
#   list(family = "lognormal", par = 0.5)   # par = log-sd
#   list(family = "gamma",     par = 1)     # par = shape (1 = exponential)
#   list(family = "chisq",     par = 3)     # par = degrees of freedom
#   list(family = "normal",    par = NA)

# ---- 1. Centred, scaled generator for any of these families ----
# Returns a B x n matrix with mean 0 and standard deviation sd.
r_centered <- function(B, n, sd, dist) {
  p <- dist$par
  x <- switch(dist$family,
    normal    = matrix(rnorm(B * n), B, n),
    lognormal = {
      m  <- exp(p^2 / 2)
      s0 <- sqrt((exp(p^2) - 1) * exp(p^2))
      (matrix(rlnorm(B * n, 0, p), B, n) - m) / s0
    },
    gamma     = (matrix(rgamma(B * n, shape = p, rate = 1), B, n) - p) / sqrt(p),
    chisq     = (matrix(rchisq(B * n, df = p), B, n) - p) / sqrt(2 * p),
    stop("Unknown family: ", dist$family)
  )
  sd * x
}

# ---- 2. Population skewness of each family ---------------------
dist_skew <- function(dist) {
  p <- dist$par
  switch(dist$family,
    normal    = 0,
    lognormal = (exp(p^2) + 2) * sqrt(exp(p^2) - 1),
    gamma     = 2 / sqrt(p),
    chisq     = sqrt(8 / p),
    stop("Unknown family: ", dist$family)
  )
}

# ---- 3. Generalised robustness curve -----------------------------
# gamma_D = 0 when  sd_i / sd_j = (g_j / g_i)^(1/3) * (n_i / n_j)^(2/3)
# (requires g_i and g_j to have the same sign and be non-zero).
curve_sd_ratio_general <- function(n_i, n_j, g_i, g_j) {
  if (g_i == 0 || g_j == 0 || sign(g_i) != sign(g_j)) return(NA_real_)
  (g_j / g_i)^(1 / 3) * (n_i / n_j)^(2 / 3)
}

# ---- 4. One simulation cell, any distributions, in chunks --------
# Chunks keep memory low when B and n are large.
sim_cell_general <- function(n_i, n_j, sd_i, sd_j = 1,
                             dist_i, dist_j = dist_i,
                             B = 1e5, alpha = 0.05, chunk = 1e5) {
  up <- 0; lo <- 0; two <- 0
  done <- 0
  while (done < B) {
    bb <- min(chunk, B - done)
    X  <- r_centered(bb, n_i, sd_i, dist_i)
    Y  <- r_centered(bb, n_j, sd_j, dist_j)
    w  <- welch_stats(X, Y)                 # from R/functions.R
    t1 <- qt(1 - alpha, w$df)
    t2 <- qt(1 - alpha / 2, w$df)
    up  <- up  + sum(w$T >  t1)
    lo  <- lo  + sum(w$T < -t1)
    two <- two + sum(abs(w$T) > t2)
    done <- done + bb
  }
  pu <- up / B; pl <- lo / B

  g_i <- dist_skew(dist_i); g_j <- dist_skew(dist_j)
  gD  <- gamma_D(n_i, n_j, sd_i, sd_j, g_i, g_j)   # from R/functions.R
  pr  <- predicted_one_sided(gD, alpha)             # from R/functions.R

  data.frame(
    n_i = n_i, n_j = n_j, sd_ratio = sd_i / sd_j,
    skew_i = g_i, skew_j = g_j, gamma_D = gD,
    upper_sim  = pu, upper_pred = unname(pr["upper"]),
    lower_sim  = pl, lower_pred = unname(pr["lower"]),
    two_sided_sim = two / B,
    # gap    = imbalance between the two tails
    # offset = common shift of both tails away from alpha
    gap       = pu - pl,
    se_gap    = sqrt((pu + pl - (pu - pl)^2) / B),
    offset    = (pu + pl) / 2 - alpha,
    se_offset = sqrt(((pu + pl) - (pu + pl)^2) / B) / 2,
    B = B
  )
}
