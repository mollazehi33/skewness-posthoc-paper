# =============================================================
# R/gap_study.R
# One reusable function for "Check 2": on the robustness curve,
# how fast do the tail gap and the common offset shrink with n?
#
# Needs R/functions.R and R/functions2.R loaded first.
# =============================================================

# run_gap_study()
#   dist         : distribution list, e.g. list(family = "gamma", par = 4)
#   base_designs : list of c(n_i, n_j) starting designs
#   multipliers  : group sizes are multiplied by each of these
#   B            : replications per cell
#   alpha        : nominal level
#   seed         : random seed (for reproducibility)
#   tag          : short name used in the output file names
#   save         : write CSV, RDS and PNG to results/ and figures/?
#
# Returns (invisibly) a list with the results table and the slopes.
run_gap_study <- function(dist,
                          base_designs = list(c(10, 40), c(10, 20), c(20, 20)),
                          multipliers  = c(1, 2, 4),
                          B     = 1e6,
                          alpha = 0.05,
                          seed  = 1,
                          tag   = "gap_study",
                          save  = TRUE) {
  set.seed(seed)
  g <- dist_skew(dist)
  cat(sprintf("Distribution: %s (par = %s), skewness = %.3f, B = %g\n",
              dist$family, format(dist$par), g, B))

  # ---- Simulate the on-curve point for every design x multiplier ----
  results <- list()
  for (d in base_designs) {
    for (m in multipliers) {
      n_i <- m * d[1]; n_j <- m * d[2]
      r   <- curve_sd_ratio_general(n_i, n_j, g, g)
      if (is.na(r)) stop("No robustness curve: the distribution has no skewness.")
      cat(sprintf("  design (%d, %d) x %d -> n = (%d, %d) ... ",
                  d[1], d[2], m, n_i, n_j))
      t0 <- Sys.time()
      cell <- sim_cell_general(n_i, n_j, sd_i = r, sd_j = 1,
                               dist_i = dist, B = B, alpha = alpha)
      cell$design     <- sprintf("(%d, %d)", d[1], d[2])
      cell$multiplier <- m
      results[[length(results) + 1]] <- cell
      cat(sprintf("%.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
    }
  }
  res <- do.call(rbind, results)
  res$family <- dist$family
  res$par    <- dist$par

  # ---- Slopes of log|gap| and log|offset| against log(multiplier) ----
  # Uses only points clearly larger than 2 Monte Carlo SEs.
  slope_of <- function(sub, what) {
    ok <- abs(sub[[what]]) > 2 * sub[[paste0("se_", what)]]
    if (sum(ok) < 2) return(NA_real_)
    unname(coef(lm(log(abs(sub[[what]][ok])) ~ log(sub$multiplier[ok])))[2])
  }
  slopes <- do.call(rbind, lapply(unique(res$design), function(des) {
    sub <- res[res$design == des, ]
    data.frame(design = des,
               gap_slope    = slope_of(sub, "gap"),
               offset_slope = slope_of(sub, "offset"),
               n_points_gap    = sum(abs(sub$gap)    > 2 * sub$se_gap),
               n_points_offset = sum(abs(sub$offset) > 2 * sub$se_offset))
  }))

  # ---- Print -----------------------------------------------------------
  show <- res[, c("design", "multiplier", "n_i", "n_j", "upper_sim", "lower_sim",
                  "gap", "se_gap", "offset", "se_offset", "two_sided_sim")]
  cat("\nResults on the curve:\n")
  print(format(show, digits = 3), row.names = FALSE)
  cat("\nSlopes (expected: gap about -1.5, offset about -1; NA = too few clear points):\n")
  print(format(slopes, digits = 3), row.names = FALSE)

  # ---- Save ------------------------------------------------------------
  if (save) {
    write.csv(res, file.path("results", paste0(tag, ".csv")), row.names = FALSE)
    saveRDS(list(results = res, slopes = slopes, dist = dist, B = B),
            file.path("results", paste0(tag, ".rds")))
    plot_gap_study(res, file.path("figures", paste0(tag, ".png")),
                   title = sprintf("%s (par = %s), skewness %.2f",
                                   dist$family, format(dist$par), g))
    cat(sprintf("\nSaved results/%s.csv, results/%s.rds and figures/%s.png\n",
                tag, tag, tag))
  }

  invisible(list(results = res, slopes = slopes))
}

# plot_gap_study(): log-log plot of |offset| and |gap| against the
# multiplier, with reference slopes and the Monte Carlo noise level.
plot_gap_study <- function(res, file, title = "") {
  png(file, width = 2000, height = 950, res = 200)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1), oma = c(0, 0, 1.5, 0))
  designs <- unique(res$design)
  cols    <- c("steelblue", "firebrick", "darkgreen", "purple", "orange")[seq_along(designs)]
  mults   <- sort(unique(res$multiplier))

  for (what in c("offset", "gap")) {
    se_col <- paste0("se_", what)
    yv <- abs(res[[what]]); yv[yv == 0] <- NA
    plot(NA, xlim = range(mults),
         ylim = range(c(yv, 2 * res[[se_col]]), na.rm = TRUE),
         log = "xy", xlab = "Multiplier of group sizes (log scale)",
         ylab = sprintf("|%s| (log scale)", what),
         main = if (what == "offset") "Common offset of both tails" else "Gap between the tails")
    for (k in seq_along(designs)) {
      sub <- res[res$design == designs[k], ]
      sub <- sub[order(sub$multiplier), ]
      clear <- abs(sub[[what]]) > 2 * sub[[se_col]]
      lines(sub$multiplier, abs(sub[[what]]), col = cols[k], lwd = 2)
      points(sub$multiplier, abs(sub[[what]]), col = cols[k],
             pch = ifelse(clear, 16, 1), cex = 1.3)
      lines(sub$multiplier, 2 * sub[[se_col]], col = cols[k], lty = 3)
    }
    ref_slope <- if (what == "offset") -1 else -1.5
    first <- res[res$design == designs[1] & res$multiplier == min(mults), what]
    if (abs(first) > 0) lines(mults, abs(first) * mults^ref_slope, lty = 2)
    legend("bottomleft", bty = "n", cex = 0.75,
           legend = c(designs, sprintf("reference slope %s", ref_slope),
                      "2 x Monte Carlo SE", "hollow point = within noise"),
           col = c(cols, "black", "grey40", "black"),
           lty = c(rep(1, length(designs)), 2, 3, NA),
           pch = c(rep(16, length(designs)), NA, NA, 1), lwd = 2)
  }
  mtext(title, outer = TRUE, cex = 1.1, font = 2)
}
