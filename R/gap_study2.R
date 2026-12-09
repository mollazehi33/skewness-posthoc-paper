# =============================================================
# R/gap_study2.R
# Gap study on the robustness curve for DIFFERENT shapes in the two
# groups, at several alpha levels.
#
# Needs R/functions.R, R/functions2.R and R/functions3.R loaded first.
# =============================================================

run_gap_study2 <- function(dist_i, dist_j = dist_i,
                           base_designs = list(c(10, 40), c(10, 20)),
                           multipliers  = c(1, 2, 4, 8),
                           B      = 2e6,
                           alphas = c(0.01, 0.025, 0.05),
                           seed   = 1,
                           tag    = "gap_study2",
                           save   = TRUE) {
  set.seed(seed)
  g_i <- dist_skew(dist_i); g_j <- dist_skew(dist_j)
  cat(sprintf("Group i: %s (par = %s), skewness %.3f\n", dist_i$family, format(dist_i$par), g_i))
  cat(sprintf("Group j: %s (par = %s), skewness %.3f\n", dist_j$family, format(dist_j$par), g_j))
  cat(sprintf("B = %g per cell\n", B))

  out <- list()
  for (d in base_designs) for (m in multipliers) {
    n_i <- m * d[1]; n_j <- m * d[2]
    r   <- curve_sd_ratio_general(n_i, n_j, g_i, g_j)
    if (is.na(r)) stop("No robustness curve: skewness must be non-zero and of the same sign.")
    cat(sprintf("  design (%d, %d) x %d -> n = (%d, %d), sd ratio %.3f ... ",
                d[1], d[2], m, n_i, n_j, r))
    t0   <- Sys.time()
    cell <- sim_cell_multi(n_i, n_j, sd_i = r, sd_j = 1,
                           dist_i = dist_i, dist_j = dist_j,
                           B = B, alphas = alphas)
    cell$design     <- sprintf("(%d, %d)", d[1], d[2])
    cell$multiplier <- m
    out[[length(out) + 1]] <- cell
    cat(sprintf("%.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  res <- do.call(rbind, out)

  # Slope of log|gap| on log(multiplier), using only points beyond 2 SE
  slopes <- do.call(rbind, lapply(
    split(res, list(res$design, res$method, res$alpha), drop = TRUE),
    function(sub) {
      ok <- abs(sub$gap) > 2 * sub$se_gap
      data.frame(design = sub$design[1], method = sub$method[1], alpha = sub$alpha[1],
                 gap_slope = if (sum(ok) >= 2)
                   unname(coef(lm(log(abs(sub$gap[ok])) ~ log(sub$multiplier[ok])))[2]) else NA,
                 n_clear_points = sum(ok))
    }))
  rownames(slopes) <- NULL

  show <- res[res$alpha == 0.05,
              c("design", "multiplier", "n_i", "n_j", "method",
                "upper", "lower", "gap", "se_gap", "offset")]
  cat("\nOn the curve, alpha = 0.05:\n")
  print(format(show, digits = 3), row.names = FALSE)
  cat("\nGap slopes (about -1 = an n^-1 term; about -1.5 = higher order):\n")
  print(format(slopes[order(slopes$alpha, slopes$method, slopes$design), ], digits = 3),
        row.names = FALSE)

  if (save) {
    write.csv(res, file.path("results", paste0(tag, ".csv")), row.names = FALSE)
    write.csv(slopes, file.path("results", paste0(tag, "_slopes.csv")), row.names = FALSE)
    plot_gap_study2(res, file.path("figures", paste0(tag, ".png")),
                    title = sprintf("%s %s vs %s %s: gap on the curve (alpha = 0.05)",
                                    dist_i$family, format(dist_i$par),
                                    dist_j$family, format(dist_j$par)))
    cat(sprintf("\nSaved results/%s.csv, results/%s_slopes.csv and figures/%s.png\n",
                tag, tag, tag))
  }
  invisible(list(results = res, slopes = slopes))
}

# |gap| against the multiplier, one panel per design, alpha = 0.05
plot_gap_study2 <- function(res, file, title = "", alpha = 0.05) {
  res <- res[res$alpha == alpha, ]
  designs <- unique(res$design)
  png(file, width = 1000 * length(designs), height = 950, res = 200)
  on.exit(dev.off())
  par(mfrow = c(1, length(designs)), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 1.5, 0))
  meths <- c("welch_t", "welch_z", "xu_h")
  cols  <- c(welch_t = "firebrick", welch_z = "darkgreen", xu_h = "steelblue")
  mults <- sort(unique(res$multiplier))
  for (des in designs) {
    sub <- res[res$design == des, ]
    yv  <- abs(sub$gap); yv[yv == 0] <- NA
    plot(NA, xlim = range(mults), ylim = range(c(yv, 2 * sub$se_gap), na.rm = TRUE),
         log = "xy", xlab = "Multiplier of group sizes (log scale)",
         ylab = "|gap| (log scale)", main = paste("Design", des))
    for (m in meths) {
      s <- sub[sub$method == m, ]; s <- s[order(s$multiplier), ]
      if (nrow(s) == 0) next
      clear <- abs(s$gap) > 2 * s$se_gap
      lines(s$multiplier, abs(s$gap), col = cols[m], lwd = 2)
      points(s$multiplier, abs(s$gap), col = cols[m], pch = ifelse(clear, 16, 1), cex = 1.3)
    }
    s0 <- sub[sub$method == "welch_t", ]; s0 <- s0[order(s0$multiplier), ]
    lines(s0$multiplier, 2 * s0$se_gap, lty = 3, col = "grey40")
    y0 <- abs(s0$gap[1])
    if (y0 > 0) {
      lines(mults, y0 * mults^(-1),   lty = 2)
      lines(mults, y0 * mults^(-1.5), lty = 4)
    }
    legend("bottomleft", bty = "n", cex = 0.75,
           legend = c("Welch, t (est. df)", "Welch, normal z", "Xu h(Tw), normal z",
                      "slope -1", "slope -1.5", "2 x Monte Carlo SE", "hollow = within noise"),
           col = c(cols, "black", "black", "grey40", "black"),
           lty = c(1, 1, 1, 2, 4, 3, NA), pch = c(16, 16, 16, NA, NA, NA, 1), lwd = 2)
  }
  mtext(title, outer = TRUE, cex = 1.05, font = 2)
}
