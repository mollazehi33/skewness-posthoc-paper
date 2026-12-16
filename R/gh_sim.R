# =============================================================
# R/gh_sim.R
# Study D: k groups, global null (all means equal), skewed data.
# Games-Howell: pair (i, j) is significant when
#   |T_ij| > qtukey(1 - alpha, k, df_ij) / sqrt(2),
# with T_ij = (mean_i - mean_j) / sqrt(s_i^2/n_i + s_j^2/n_j) and
# Welch df_ij. For i < j, "upper" means group i declared larger.
#
# Every simulated replicate is tested with two kinds of threshold:
#   estimated : df_ij estimated from the sample variances (the procedure
#               as used in practice)
#   fixed     : df_ij computed from the population variances, the same
#               fixed thresholds as the first-order predictions
#               (Propositions 2.2 and 2.3; scripts/07)
# The fixed-threshold results carry the suffix "_fixed".
#
# Records per alpha and kind of threshold:
#   fw_two   : P(any pair significant)            two-sided familywise error
#   fw_upper : P(any pair with T_ij >  crit)      directional, one way
#   fw_lower : P(any pair with T_ij < -crit)      directional, other way
#   fw_both  : P(rejections in both directions in the same replicate)
#   ctrl_*   : many-to-one comparisons with group `control`, one-sided,
#              Bonferroni-Welch critical value qt(1 - alpha/(k-1), df)
#              (a simple stand-in for a Dunnett-type procedure)
# Standard errors of the imbalances are exact: they use the replicate-level
# difference D_b = 1{some upper} - 1{some lower}, whose variance is
# P(exactly one direction) - imbalance^2.
# Per pair: one-sided Games-Howell rates, plain one-sided Welch rates,
# gamma_D and the first-order prediction for the plain one-sided rates.
#
# Needs R/functions.R and R/functions2.R loaded first.
# =============================================================

# Fast Games-Howell critical value: qtukey is slow, so interpolate it
# on a grid in 1/df (very smooth in 1/df).
gh_crit_fun <- function(alpha, k) {
  dfs <- c(exp(seq(log(2), log(5000), length.out = 150)), 1e6)
  q   <- sapply(dfs, function(d) qtukey(1 - alpha, nmeans = k, df = d)) / sqrt(2)
  f   <- approxfun(1 / dfs, q, rule = 2)
  function(df) f(1 / df)
}

# Standard deviations that put EVERY pair on its robustness curve:
#   gamma_g sd_g^3 / n_g^2 equal for all g
#   => sd_g = (n_g / n_1)^(2/3) * (gamma_1 / gamma_g)^(1/3)
on_curve_sds <- function(ns, dists) {
  g <- sapply(dists, dist_skew)
  if (any(g == 0) || length(unique(sign(g))) > 1)
    stop("All groups need non-zero skewness of the same sign.")
  (ns / ns[1])^(2 / 3) * (g[1] / g)^(1 / 3)
}

# Welch-Satterthwaite df at the population variances
welch_df_pop <- function(ns, sds, i, j) {
  bi <- sds[i]^2 / ns[i]; bj <- sds[j]^2 / ns[j]
  (bi + bj)^2 / (bi^2 / (ns[i] - 1) + bj^2 / (ns[j] - 1))
}

# counts for one kind of threshold: U, L are logical bb x P matrices
tally_dir <- function(U, L) {
  aU <- rowSums(U) > 0; aL <- rowSums(L) > 0
  c(up = sum(aU), lo = sum(aL), two = sum(aU | aL), both = sum(aU & aL))
}

gh_sim_cell <- function(ns, sds, dists, B = 2e5,
                        alphas = c(0.01, 0.05), control = 1, chunk = 5e4) {
  k     <- length(ns)
  pairs <- t(combn(k, 2)); P <- nrow(pairs)
  na    <- length(alphas)
  crit  <- lapply(alphas, function(a) gh_crit_fun(a, k))

  # pairs that involve the control; sign so that s * T = (mean_g - mean_control)/SE
  cidx  <- which(pairs[, 1] == control | pairs[, 2] == control)
  csign <- ifelse(pairs[cidx, 2] == control, 1, -1)

  # fixed thresholds at the population df (one per pair and alpha)
  dfp   <- apply(pairs, 1, function(p) welch_df_pop(ns, sds, p[1], p[2]))
  cfix  <- sapply(alphas, function(a) qtukey(1 - a, k, dfp) / sqrt(2))   # P x na
  cfix  <- matrix(cfix, P, na)
  tfix  <- matrix(sapply(alphas, function(a) qt(1 - a / (k - 1), dfp[cidx])),
                  length(cidx), na)

  # counters: rows = alpha; columns up, lo, two, both
  cnt <- list(est = matrix(0, na, 4), fixed = matrix(0, na, 4),
              ctrl_est = matrix(0, na, 4), ctrl_fixed = matrix(0, na, 4))
  gh_up <- gh_lo <- mg_up <- mg_lo <- matrix(0, P, na)

  done <- 0
  while (done < B) {
    bb <- min(chunk, B - done)
    M <- V <- matrix(0, bb, k)
    for (g in seq_len(k)) {
      X      <- r_centered(bb, ns[g], sds[g], dists[[g]])
      M[, g] <- rowMeans(X)
      V[, g] <- rowSums((X - M[, g])^2) / (ns[g] - 1) / ns[g]   # s_g^2 / n_g
    }
    Tm <- Dm <- matrix(0, bb, P)
    for (p in seq_len(P)) {
      i <- pairs[p, 1]; j <- pairs[p, 2]
      se2     <- V[, i] + V[, j]
      Tm[, p] <- (M[, i] - M[, j]) / sqrt(se2)
      Dm[, p] <- se2^2 / (V[, i]^2 / (ns[i] - 1) + V[, j]^2 / (ns[j] - 1))
    }
    for (a in seq_len(na)) {
      # all pairs, estimated df
      C  <- matrix(crit[[a]](as.vector(Dm)), bb, P)
      U  <- Tm >  C
      L  <- Tm < -C
      cnt$est[a, ] <- cnt$est[a, ] + tally_dir(U, L)
      gh_up[, a] <- gh_up[, a] + colSums(U)
      gh_lo[, a] <- gh_lo[, a] + colSums(L)

      # all pairs, fixed thresholds at the population df
      Cf <- matrix(cfix[, a], bb, P, byrow = TRUE)
      cnt$fixed[a, ] <- cnt$fixed[a, ] + tally_dir(Tm > Cf, Tm < -Cf)

      tq <- matrix(qt(1 - alphas[a], as.vector(Dm)), bb, P)
      mg_up[, a] <- mg_up[, a] + colSums(Tm >  tq)
      mg_lo[, a] <- mg_lo[, a] + colSums(Tm < -tq)

      Tc <- sweep(Tm[, cidx, drop = FALSE], 2, csign, "*")
      tb <- matrix(qt(1 - alphas[a] / (k - 1), as.vector(Dm[, cidx, drop = FALSE])),
                   bb, length(cidx))
      cnt$ctrl_est[a, ] <- cnt$ctrl_est[a, ] + tally_dir(Tc > tb, Tc < -tb)
      tbf <- matrix(tfix[, a], bb, length(cidx), byrow = TRUE)
      cnt$ctrl_fixed[a, ] <- cnt$ctrl_fixed[a, ] + tally_dir(Tc > tbf, Tc < -tbf)
    }
    done <- done + bb
  }

  se_p <- function(p) sqrt(p * (1 - p) / B)
  # exact SE of an imbalance from the replicate-level difference D_b
  se_imb <- function(m) {
    d  <- (m[, 1] - m[, 2]) / B                 # imbalance
    nz <- (m[, 1] + m[, 2] - 2 * m[, 4]) / B    # P(exactly one direction)
    sqrt(pmax(nz - d^2, 0) / B)
  }
  e <- cnt$est; f <- cnt$fixed; ce <- cnt$ctrl_est; cf <- cnt$ctrl_fixed
  fam <- data.frame(
    alpha = alphas,
    fw_two = e[, 3] / B, se_fw_two = se_p(e[, 3] / B),
    fw_upper = e[, 1] / B, fw_lower = e[, 2] / B, fw_both = e[, 4] / B,
    fw_imbalance = (e[, 1] - e[, 2]) / B, se_fw_imbalance = se_imb(e),
    ctrl_upper = ce[, 1] / B, ctrl_lower = ce[, 2] / B, ctrl_both = ce[, 4] / B,
    ctrl_imbalance = (ce[, 1] - ce[, 2]) / B, se_ctrl_imbalance = se_imb(ce),
    fw_two_fixed = f[, 3] / B, se_fw_two_fixed = se_p(f[, 3] / B),
    fw_imbalance_fixed = (f[, 1] - f[, 2]) / B, se_fw_imbalance_fixed = se_imb(f),
    ctrl_imbalance_fixed = (cf[, 1] - cf[, 2]) / B, se_ctrl_imbalance_fixed = se_imb(cf),
    B = B
  )

  g <- sapply(dists, dist_skew)
  pr <- list()
  for (a in seq_len(na)) for (p in seq_len(P)) {
    i <- pairs[p, 1]; j <- pairs[p, 2]
    gD <- gamma_D(ns[i], ns[j], sds[i], sds[j], g[i], g[j])
    p1 <- predicted_one_sided(gD, alphas[a])
    pr[[length(pr) + 1]] <- data.frame(
      alpha = alphas[a], pair = sprintf("%d-%d", i, j),
      n_i = ns[i], n_j = ns[j], sd_i = sds[i], sd_j = sds[j], gamma_D = gD,
      gh_upper = gh_up[p, a] / B, gh_lower = gh_lo[p, a] / B,
      welch_upper = mg_up[p, a] / B, welch_lower = mg_lo[p, a] / B,
      pred1_upper = unname(p1["upper"]), pred1_lower = unname(p1["lower"])
    )
  }
  list(family = fam, pairs = do.call(rbind, pr))
}

# designs: list of list(name = , ns = , sds = numeric or "curve", dists = list(...))
run_gh_study <- function(designs, multipliers = c(1, 2, 4), B = 2e5,
                         alphas = c(0.01, 0.05), seed = 1,
                         tag = "gh_study", save = TRUE) {
  set.seed(seed)
  fam_all <- list(); pair_all <- list()
  for (d in designs) for (m in multipliers) {
    ns  <- m * d$ns
    sds <- if (identical(d$sds, "curve")) on_curve_sds(ns, d$dists) else d$sds
    cat(sprintf("  %s x %d: n = (%s), sd = (%s) ... ", d$name, m,
                paste(ns, collapse = ", "), paste(round(sds, 3), collapse = ", ")))
    t0  <- Sys.time()
    out <- gh_sim_cell(ns, sds, d$dists, B = B, alphas = alphas)
    lab <- data.frame(design = d$name, k = length(ns), multiplier = m,
                      ns = paste(ns, collapse = "/"),
                      sds = paste(round(sds, 3), collapse = "/"),
                      dists = paste(sapply(d$dists, function(z) paste0(z$family, "_", z$par)),
                                    collapse = "/"))
    fam_all[[length(fam_all) + 1]]   <- cbind(lab, out$family)
    pair_all[[length(pair_all) + 1]] <- cbind(lab[rep(1, nrow(out$pairs)), ], out$pairs)
    cat(sprintf("%.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  fam   <- do.call(rbind, fam_all);  rownames(fam) <- NULL
  pairs <- do.call(rbind, pair_all); rownames(pairs) <- NULL

  cat("\nFamilywise results, alpha = 0.05:\n")
  print(format(fam[fam$alpha == 0.05,
                   c("design", "multiplier", "fw_two", "fw_two_fixed",
                     "fw_imbalance", "fw_imbalance_fixed", "se_fw_imbalance",
                     "ctrl_imbalance", "ctrl_imbalance_fixed")],
               digits = 3), row.names = FALSE)

  if (save) {
    write.csv(fam,   file.path("results", paste0(tag, "_family.csv")), row.names = FALSE)
    write.csv(pairs, file.path("results", paste0(tag, "_pairs.csv")),  row.names = FALSE)
    plot_gh_study(fam, file.path("figures", paste0(tag, ".png")))
    cat(sprintf("\nSaved results/%s_family.csv, results/%s_pairs.csv and figures/%s.png\n",
                tag, tag, tag))
  }
  invisible(list(family = fam, pairs = pairs))
}

# Left: two-sided familywise error. Right: directional imbalance.
plot_gh_study <- function(fam, file, alpha = 0.05) {
  f <- fam[fam$alpha == alpha, ]
  designs <- unique(f$design)
  cols <- c("steelblue", "firebrick", "darkgreen", "purple", "orange",
            "black", "brown", "deeppink")[seq_along(designs)]
  mults <- sort(unique(f$multiplier))
  png(file, width = 2000, height = 950, res = 200)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
  plot(NA, xlim = range(mults), ylim = range(c(f$fw_two, alpha)), log = "x",
       xlab = "Multiplier of group sizes", ylab = "P(any pair significant)",
       main = "Two-sided familywise error")
  abline(h = alpha, lty = 2)
  for (k in seq_along(designs)) {
    s <- f[f$design == designs[k], ]; s <- s[order(s$multiplier), ]
    lines(s$multiplier, s$fw_two, col = cols[k], lwd = 2, type = "b", pch = 16)
  }
  plot(NA, xlim = range(mults), ylim = range(c(f$fw_imbalance, 0, 2 * f$se_fw_imbalance,
                                              -2 * f$se_fw_imbalance)),
       log = "x", xlab = "Multiplier of group sizes",
       ylab = "fw_upper - fw_lower", main = "Directional imbalance")
  abline(h = 0, lty = 2)
  for (k in seq_along(designs)) {
    s <- f[f$design == designs[k], ]; s <- s[order(s$multiplier), ]
    lines(s$multiplier, s$fw_imbalance, col = cols[k], lwd = 2, type = "b", pch = 16)
    arrows(s$multiplier, s$fw_imbalance - 2 * s$se_fw_imbalance,
           s$multiplier, s$fw_imbalance + 2 * s$se_fw_imbalance,
           angle = 90, code = 3, length = 0.03, col = cols[k])
  }
  legend("topright", legend = designs, col = cols, lwd = 2, bty = "n", cex = 0.7)
}
