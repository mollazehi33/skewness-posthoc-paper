# =============================================================
# scripts/01_check_curve.R
# Check 1: does the one-sided Welch error equal alpha ON the
# predicted robustness curve, and drift away from alpha OFF it?
#
# Run from the RStudio project (no setwd needed):
#   source("scripts/01_check_curve.R")
# Time: about 1-3 minutes with B = 1e5 (depends on your PC).
# =============================================================

source("R/functions.R")
set.seed(20261205)

# ---- Settings ---------------------------------------------------
alpha <- 0.05
B     <- 1e5          # replications per cell (raise to 2e5 for the paper)
s     <- 0.5          # lognormal log-sd -> skewness about 1.75

# Designs: (n_i, n_j). Group i is the one whose sd we vary.
designs <- list(c(10, 40), c(10, 20), c(20, 20))

# sd ratios to try (log-spaced from 0.2 to 4), plus the curve point
base_ratios <- exp(seq(log(0.2), log(4), length.out = 13))

# ---- Run the simulation ---------------------------------------
results <- list()
for (d in designs) {
  n_i <- d[1]; n_j <- d[2]
  r_curve <- curve_sd_ratio(n_i, n_j)
  ratios  <- sort(c(base_ratios, r_curve))
  cat(sprintf("Design n_i = %d, n_j = %d (curve at sd ratio %.3f)\n",
              n_i, n_j, r_curve))
  for (r in ratios) {
    cell <- sim_cell(n_i, n_j, sd_i = r, sd_j = 1, s = s, B = B, alpha = alpha)
    cell$on_curve <- isTRUE(all.equal(r, r_curve))
    results[[length(results) + 1]] <- cell
  }
}
res <- do.call(rbind, results)

# Monte Carlo standard error of a rate near alpha
mc_se <- sqrt(alpha * (1 - alpha) / B)
cat(sprintf("\nSkewness = %.3f,  B = %g,  Monte Carlo SE = %.4f\n",
            lognormal_skewness(s), B, mc_se))

# ---- Save --------------------------------------------------------
write.csv(res, "results/01_curve_check.csv", row.names = FALSE)
saveRDS(res, "results/01_curve_check.rds")

# ---- Quick look at the points ON the curve ------------------------
print(round(res[res$on_curve, ], 4))

# ---- Figure 1: error vs sd ratio, one panel per design ------------
png("figures/01_curve_check.png", width = 2400, height = 900, res = 200)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))
for (d in designs) {
  sub <- res[res$n_i == d[1] & res$n_j == d[2], ]
  yl  <- range(c(sub$upper_sim, sub$lower_sim, sub$upper_pred, sub$lower_pred))
  plot(sub$sd_ratio, sub$upper_sim, log = "x", ylim = yl, pch = 16, col = "steelblue",
       xlab = expression(sigma[i] / sigma[j] ~ "(log scale)"),
       ylab = "One-sided Type I error",
       main = sprintf("n_i = %d, n_j = %d", d[1], d[2]))
  lines(sub$sd_ratio, sub$upper_pred, col = "steelblue", lwd = 2)
  points(sub$sd_ratio, sub$lower_sim, pch = 17, col = "firebrick")
  lines(sub$sd_ratio, sub$lower_pred, col = "firebrick", lwd = 2)
  abline(h = alpha, lty = 2)
  abline(h = alpha + c(-2, 2) * mc_se, lty = 3, col = "grey50")
  abline(v = curve_sd_ratio(d[1], d[2]), lty = 1, col = "darkgreen")
  if (identical(d, designs[[1]]))
    legend("topleft", bty = "n", cex = 0.85,
           legend = c("upper tail: simulated", "upper tail: predicted",
                      "lower tail: simulated", "lower tail: predicted",
                      "robustness curve"),
           col = c("steelblue", "steelblue", "firebrick", "firebrick", "darkgreen"),
           pch = c(16, NA, 17, NA, NA), lty = c(NA, 1, NA, 1, 1), lwd = 2)
}
dev.off()

# ---- Figure 2: predicted vs simulated (calibration) -------------
png("figures/01_calibration.png", width = 1200, height = 1200, res = 200)
pred <- c(res$upper_pred, res$lower_pred)
sim  <- c(res$upper_sim,  res$lower_sim)
plot(pred, sim, pch = 16, col = rgb(0, 0, 0, 0.6),
     xlab = "Predicted one-sided error (Theorem 1)",
     ylab = "Simulated one-sided error",
     main = "Calibration of the first-order formula")
abline(0, 1, col = "darkgreen", lwd = 2)
dev.off()

cat("\nDone. Results in results/, figures in figures/.\n")
