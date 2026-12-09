# =============================================================
# R/classifier.R
# Study E: how well does the estimated pairwise skewness coefficient
# flag the comparisons that are truly "at risk" (|gamma_D| above a
# Bradley threshold), with small samples?
#
# Needs R/functions.R and R/functions2.R loaded first.
# =============================================================

# Plug-in estimate of gamma_D for B replicates (rows of X and Y),
# using unbiased variances and the unbiased third cumulant
#   k3 = n / ((n - 1)(n - 2)) * sum((x - mean)^3)
est_gamma_D <- function(X, Y) {
  n_i <- ncol(X); n_j <- ncol(Y)
  cx  <- X - rowMeans(X); cy <- Y - rowMeans(Y)
  s2x <- rowSums(cx^2) / (n_i - 1)
  s2y <- rowSums(cy^2) / (n_j - 1)
  k3x <- rowSums(cx^3) * n_i / ((n_i - 1) * (n_i - 2))
  k3y <- rowSums(cy^3) * n_j / ((n_j - 1) * (n_j - 2))
  (k3x / n_i^2 - k3y / n_j^2) / (s2x / n_i + s2y / n_j)^1.5
}

# settings: data frame with columns dist_i, dist_j (names in `catalog`),
#           n_i, n_j, sd_ratio (sd_i / sd_j, with sd_j = 1)
# thresholds: named vector of |gamma_D| cut-offs
run_classifier_study <- function(settings, catalog, R = 2000,
                                 thresholds = c(stringent = 0.0454, liberal = 0.2269),
                                 seed = 1, tag = "classifier_study", save = TRUE) {
  set.seed(seed)
  rows <- vector("list", nrow(settings))
  for (s in seq_len(nrow(settings))) {
    st <- settings[s, ]
    di <- catalog[[st$dist_i]]; dj <- catalog[[st$dist_j]]
    X  <- r_centered(R, st$n_i, st$sd_ratio, di)
    Y  <- r_centered(R, st$n_j, 1, dj)
    est  <- est_gamma_D(X, Y)
    true <- gamma_D(st$n_i, st$n_j, st$sd_ratio, 1, dist_skew(di), dist_skew(dj))
    r <- data.frame(st, gamma_D = true,
                    est_median = median(est), est_sd = sd(est))
    for (nm in names(thresholds)) {
      r[[paste0("true_", nm)]] <- abs(true) > thresholds[nm]
      r[[paste0("flag_", nm)]] <- mean(abs(est) > thresholds[nm])   # flag rate
    }
    # how often the estimated sign is right (when gamma_D is not tiny)
    r$sign_correct <- if (abs(true) > 0.01) mean(sign(est) == sign(true)) else NA
    rows[[s]] <- r
  }
  res <- do.call(rbind, rows)
  res$n_min <- pmin(res$n_i, res$n_j)

  # Sensitivity = mean flag rate over truly at-risk settings,
  # specificity = mean (1 - flag rate) over settings not at risk,
  # overall and by size of the smaller group.
  summ <- list()
  for (nm in names(thresholds)) {
    for (grp in c("all", sort(unique(res$n_min)))) {
      sub <- if (grp == "all") res else res[res$n_min == as.numeric(grp), ]
      tr  <- sub[[paste0("true_", nm)]]; fl <- sub[[paste0("flag_", nm)]]
      summ[[length(summ) + 1]] <- data.frame(
        threshold = nm, cutoff = thresholds[[nm]], n_min = grp,
        settings_at_risk = sum(tr), settings_not_at_risk = sum(!tr),
        sensitivity = if (any(tr))  mean(fl[tr])      else NA,
        specificity = if (any(!tr)) mean(1 - fl[!tr]) else NA)
    }
  }
  summ <- do.call(rbind, summ)

  cat("\nClassification of 'at risk' comparisons:\n")
  print(format(summ, digits = 3), row.names = FALSE)
  cat(sprintf("\nMedian probability of the correct sign (|gamma_D| > 0.01): %.3f\n",
              median(res$sign_correct, na.rm = TRUE)))

  if (save) {
    write.csv(res,  file.path("results", paste0(tag, "_settings.csv")), row.names = FALSE)
    write.csv(summ, file.path("results", paste0(tag, "_summary.csv")),  row.names = FALSE)
    png(file.path("figures", paste0(tag, ".png")), width = 2000, height = 950, res = 200)
    par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
    for (nm in names(thresholds)) {
      plot(abs(res$gamma_D), res[[paste0("flag_", nm)]], log = "x", pch = 16,
           col = adjustcolor(c("firebrick", "steelblue", "darkgreen")[
                   as.integer(factor(res$n_min))], 0.6),
           xlab = "True |gamma_D| (log scale)", ylab = "Flag rate",
           main = sprintf("%s threshold (%.4f)", nm, thresholds[[nm]]))
      abline(v = thresholds[[nm]], lty = 2)
      legend("topleft", bty = "n", cex = 0.8, pch = 16,
             col = c("firebrick", "steelblue", "darkgreen")[seq_along(levels(factor(res$n_min)))],
             legend = paste("smaller group n =", levels(factor(res$n_min))))
    }
    dev.off()
    cat(sprintf("\nSaved results/%s_settings.csv, results/%s_summary.csv and figures/%s.png\n",
                tag, tag, tag))
  }
  invisible(list(settings = res, summary = summ))
}
