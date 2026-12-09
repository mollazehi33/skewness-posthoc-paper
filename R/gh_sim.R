# =============================================================
# R/gh_sim.R
# Study D: k groups, global null (all means equal), skewed data.
# Games-Howell: pair (i, j) is significant when
#   |T_ij| > qtukey(1 - alpha, k, df_ij) / sqrt(2),
# with T_ij = (mean_i - mean_j) / sqrt(s_i^2/n_i + s_j^2/n_j) and
# Welch df_ij. For i < j, "upper" means group i declared larger.
#
# Records per alpha:
#   fw_two   : P(any pair significant)            two-sided familywise error
#   fw_upper : P(any pair with T_ij >  crit)      directional, one way
#   fw_lower : P(any pair with T_ij < -crit)      directional, other way
#   ctrl_*   : many-to-one comparisons with group `control`, one-sided,
#              Bonferroni-Welch critical value qt(1 - alpha/(k-1), df)
#              (a simple stand-in for a Dunnett-type procedure)
# and per pair: one-sided Games-Howell rates, plain one-sided Welch rates,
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

gh_sim_cell <- function(ns, sds, dists, B = 2e5,
                        alphas = c(0.01, 0.05), control = 1, chunk = 5e4) {
  k     <- length(ns)
  pairs <- t(combn(k, 2)); P <- nrow(pairs)
  na    <- length(alphas)
  crit  <- lapply(alphas, function(a) gh_crit_fun(a, k))

  # pairs that involve the control; sign so that s * T = (mean_g - mean_control)/SE
  cidx  <- which(pairs[, 1] == control | pairs[, 2] == control)
  csign <- ifelse(pairs[cidx, 2] == control, 1, -1)

  fw_two <- fw_up <- fw_lo <- ctrl_up <- ctrl_lo <- numeric(na)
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
      C  <- matrix(crit[[a]](as.vector(Dm)), bb, P)
      U  <- Tm >  C
      L  <- Tm < -C
      fw_up[a]  <- fw_up[a]  + sum(rowSums(U) > 0)
      fw_lo[a]  <- fw_lo[a]  + sum(rowSums(L) > 0)
      fw_two[a] <- fw_two[a] + sum(rowSums(U | L) > 0)
      gh_up[, a] <- gh_up[, a] + colSums(U)
      gh_lo[, a] <- gh_lo[, a] + colSums(L)

      tq <- matrix(qt(1 - alphas[a], as.vector(Dm)), bb, P)
      mg_up[, a] <- mg_up[, a] + colSums(Tm >  tq)
      mg_lo[, a] <- mg_lo[, a] + colSums(Tm < -tq)

      Tc <- sweep(Tm[, cidx, drop = FALSE], 2, csign, "*")
      tb <- matrix(qt(1 - alphas[a] / (k - 1), as.vector(Dm[, cidx, drop = FALSE])),
                   bb, length(cidx))
      ctrl_up[a] <- ctrl_up[a] + sum(rowSums(Tc >  tb) > 0)
      ctrl_lo[a] <- ctrl_lo[a] + sum(rowSums(Tc < -tb) > 0)
    }
    done <- done + bb
  }

  se_p <- function(p) sqrt(p * (1 - p) / B)
  fam <- data.frame(
    alpha = alphas,
    fw_two = fw_two / B, se_fw_two = se_p(fw_two / B),
    fw_upper = fw_up / B, fw_lower = fw_lo / B,
    fw_imbalance = (fw_up - fw_lo) / B,
    se_fw_imbalance = sqrt(((fw_up + fw_lo) / B - ((fw_up - fw_lo) / B)^2) / B),
    ctrl_upper = ctrl_up / B, ctrl_lower = ctrl_lo / B,
    ctrl_imbalance = (ctrl_up - ctrl_lo) / B,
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
                   c("design", "multiplier", "fw_two", "fw_upper", "fw_lower",
                     "fw_imbalance", "se_fw_imbalance", "ctrl_imbalance")],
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
