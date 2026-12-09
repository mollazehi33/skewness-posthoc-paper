# =============================================================
# R/crit_study.R
# Check 2e: is the n^(-1) gap on the robustness curve caused by the
# statistic T itself, or by the ESTIMATED Welch degrees of freedom?
#
# The same simulated T is compared with three critical values:
#   "normal"  : fixed normal quantile z
#   "true_df" : t quantile with the TRUE (population) Welch df
#   "est_df"  : t quantile with the ESTIMATED Welch df (Welch / Games-Howell)
#
# Needs R/functions.R and R/functions2.R loaded first.
# =============================================================

# Population (true) Welch-Satterthwaite degrees of freedom
true_welch_df <- function(n_i, n_j, sd_i, sd_j) {
  wi <- sd_i^2 / n_i; wj <- sd_j^2 / n_j
  (wi + wj)^2 / (wi^2 / (n_i - 1) + wj^2 / (n_j - 1))
}

# One cell: counts for the three critical values on the same data
sim_cell_crit <- function(n_i, n_j, sd_i, sd_j = 1, dist_i, dist_j = dist_i,
                          B = 1e6, alpha = 0.05, chunk = 1e5) {
  nu  <- true_welch_df(n_i, n_j, sd_i, sd_j)
  cz  <- qnorm(1 - alpha)
  ctd <- qt(1 - alpha, nu)
  up  <- c(normal = 0, true_df = 0, est_df = 0); lo <- up
  done <- 0
  while (done < B) {
    bb <- min(chunk, B - done)
    X  <- r_centered(bb, n_i, sd_i, dist_i)
    Y  <- r_centered(bb, n_j, sd_j, dist_j)
    w  <- welch_stats(X, Y)
    ced <- qt(1 - alpha, w$df)                  # estimated df, per replicate
    up <- up + c(sum(w$T >  cz), sum(w$T >  ctd), sum(w$T >  ced))
    lo <- lo + c(sum(w$T < -cz), sum(w$T < -ctd), sum(w$T < -ced))
    done <- done + bb
  }
  pu <- up / B; pl <- lo / B
  data.frame(
    n_i = n_i, n_j = n_j, sd_ratio = sd_i / sd_j, true_df = nu,
    crit   = names(pu),
    upper  = as.numeric(pu),
    lower  = as.numeric(pl),
    gap    = as.numeric(pu - pl),
    se_gap = as.numeric(sqrt((pu + pl - (pu - pl)^2) / B)),
    offset = as.numeric((pu + pl) / 2 - alpha),
    B = B
  )
}

# Full study: on-curve point for each design x multiplier
run_crit_study <- function(dist,
                           base_designs = list(c(10, 40), c(10, 20)),
                           multipliers  = c(1, 2, 4, 8),
                           B = 4e6, alpha = 0.05, seed = 1,
                           tag = "crit_study", save = TRUE) {
  set.seed(seed)
  g <- dist_skew(dist)
  cat(sprintf("Distribution: %s (par = %s), skewness = %.3f, B = %g\n",
              dist$family, format(dist$par), g, B))
  out <- list()
  for (d in base_designs) for (m in multipliers) {
    n_i <- m * d[1]; n_j <- m * d[2]
    r <- curve_sd_ratio_general(n_i, n_j, g, g)
    cat(sprintf("  design (%d, %d) x %d -> n = (%d, %d) ... ", d[1], d[2], m, n_i, n_j))
    t0 <- Sys.time()
    cell <- sim_cell_crit(n_i, n_j, sd_i = r, sd_j = 1, dist_i = dist, B = B, alpha = alpha)
    cell$design <- sprintf("(%d, %d)", d[1], d[2]); cell$multiplier <- m
    out[[length(out) + 1]] <- cell
    cat(sprintf("%.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  res <- do.call(rbind, out)

  # Slopes of log|gap| vs log(multiplier), per design and critical value
  slopes <- do.call(rbind, lapply(split(res, list(res$design, res$crit), drop = TRUE),
    function(sub) {
      ok <- abs(sub$gap) > 2 * sub$se_gap
      data.frame(design = sub$design[1], crit = sub$crit[1],
                 gap_slope = if (sum(ok) >= 2)
                   unname(coef(lm(log(abs(sub$gap[ok])) ~ log(sub$multiplier[ok])))[2]) else NA,
                 n_clear_points = sum(ok))
    }))
  rownames(slopes) <- NULL

  cat("\nGap between the tails on the curve:\n")
  print(format(res[, c("design", "multiplier", "n_i", "n_j", "crit",
                       "upper", "lower", "gap", "se_gap")], digits = 3), row.names = FALSE)
  cat("\nGap slopes (about -1.5 = higher order; about -1 = an n^(-1) term):\n")
  print(format(slopes[order(slopes$design, slopes$crit), ], digits = 3), row.names = FALSE)

  if (save) {
    write.csv(res, file.path("results", paste0(tag, ".csv")), row.names = FALSE)
    saveRDS(list(results = res, slopes = slopes, dist = dist, B = B),
            file.path("results", paste0(tag, ".rds")))
    plot_crit_study(res, file.path("figures", paste0(tag, ".png")),
                    title = sprintf("%s (par = %s): gap on the curve by critical value",
                                    dist$family, format(dist$par)))
    cat(sprintf("\nSaved results/%s.csv, results/%s.rds and figures/%s.png\n", tag, tag, tag))
  }
  invisible(list(results = res, slopes = slopes))
}

# One panel per design: |gap| vs multiplier for the three critical values
plot_crit_study <- function(res, file, title = "") {
  designs <- unique(res$design)
  png(file, width = 1000 * length(designs), height = 950, res = 200)
  on.exit(dev.off())
  par(mfrow = c(1, length(designs)), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 1.5, 0))
  crits <- c("normal", "true_df", "est_df")
  cols  <- c(normal = "darkgreen", true_df = "steelblue", est_df = "firebrick")
  mults <- sort(unique(res$multiplier))
  for (des in designs) {
    sub <- res[res$design == des, ]
    yv  <- abs(sub$gap); yv[yv == 0] <- NA
    plot(NA, xlim = range(mults), ylim = range(c(yv, 2 * sub$se_gap), na.rm = TRUE),
         log = "xy", xlab = "Multiplier of group sizes (log scale)",
         ylab = "|gap| (log scale)", main = paste("Design", des))
    for (cr in crits) {
      s <- sub[sub$crit == cr, ]; s <- s[order(s$multiplier), ]
      clear <- abs(s$gap) > 2 * s$se_gap
      lines(s$multiplier, abs(s$gap), col = cols[cr], lwd = 2)
      points(s$multiplier, abs(s$gap), col = cols[cr], pch = ifelse(clear, 16, 1), cex = 1.3)
    }
    lines(mults, 2 * sub$se_gap[sub$crit == "est_df"][order(sub$multiplier[sub$crit == "est_df"])],
          lty = 3, col = "grey40")
    y0 <- max(abs(sub$gap[sub$multiplier == min(mults)]))
    lines(mults, y0 * mults^(-1),   lty = 2)
    lines(mults, y0 * mults^(-1.5), lty = 4)
    legend("bottomleft", bty = "n", cex = 0.75,
           legend = c("normal z", "t, true df", "t, estimated df (Welch/GH)",
                      "slope -1", "slope -1.5", "2 x Monte Carlo SE", "hollow = within noise"),
           col = c(cols, "black", "black", "grey40", "black"),
           lty = c(1, 1, 1, 2, 4, 3, NA), pch = c(16, 16, 16, NA, NA, NA, 1), lwd = 2)
  }
  mtext(title, outer = TRUE, cex = 1.05, font = 2)
}
