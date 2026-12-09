# =============================================================
# scripts/03_other_distributions.R
# Check 3: does the robustness curve, and the first-order formula,
# hold for other skewed distributions and for groups with
# DIFFERENT shapes?
#
# Same shape in both groups: curve at (n_i/n_j)^(2/3)
# Different shapes:          curve at (g_j/g_i)^(1/3) * (n_i/n_j)^(2/3)
#
# Run:  source("scripts/03_other_distributions.R")
# Time: roughly 3-8 minutes (B = 1e5 per cell, about 110 cells).
# =============================================================

source("R/functions.R")
source("R/functions2.R")
set.seed(20261207)

alpha <- 0.05
B     <- 1e5
n_i   <- 10; n_j <- 20            # one design; group i is the smaller one
base_ratios <- exp(seq(log(0.2), log(4), length.out = 13))

# ---- Settings: (distribution of group i, distribution of group j) ---
settings <- list(
  "Normal (control)"           = list(list(family = "normal",    par = NA),
                                      list(family = "normal",    par = NA)),
  "Lognormal s = 0.25"         = list(list(family = "lognormal", par = 0.25),
                                      list(family = "lognormal", par = 0.25)),
  "Lognormal s = 0.75"         = list(list(family = "lognormal", par = 0.75),
                                      list(family = "lognormal", par = 0.75)),
  "Gamma shape 1 (exponential)" = list(list(family = "gamma",    par = 1),
                                      list(family = "gamma",     par = 1)),
  "Gamma shape 4"              = list(list(family = "gamma",     par = 4),
                                      list(family = "gamma",     par = 4)),
  "Chi-square df = 3"          = list(list(family = "chisq",     par = 3),
                                      list(family = "chisq",     par = 3)),
  "Mixed: lognormal 0.5 / gamma 1" = list(list(family = "lognormal", par = 0.5),
                                          list(family = "gamma",     par = 1)),
  "Mixed: gamma 4 / lognormal 0.75" = list(list(family = "gamma",    par = 4),
                                           list(family = "lognormal", par = 0.75))
)

# ---- Run -----------------------------------------------------------
results <- list()
for (nm in names(settings)) {
  di <- settings[[nm]][[1]]; dj <- settings[[nm]][[2]]
  gi <- dist_skew(di); gj <- dist_skew(dj)
  r_curve <- curve_sd_ratio_general(n_i, n_j, gi, gj)
  ratios  <- sort(unique(c(base_ratios, if (!is.na(r_curve)) r_curve)))
  cat(sprintf("%-32s skew_i = %.2f, skew_j = %.2f, curve at %s\n", nm, gi, gj,
              ifelse(is.na(r_curve), "none (no skewness)", sprintf("%.3f", r_curve))))
  for (r in ratios) {
    cell <- sim_cell_general(n_i, n_j, sd_i = r, sd_j = 1,
                             dist_i = di, dist_j = dj, B = B, alpha = alpha)
    cell$setting  <- nm
    cell$on_curve <- !is.na(r_curve) && isTRUE(all.equal(r, r_curve))
    results[[length(results) + 1]] <- cell
  }
}
res <- do.call(rbind, results)

write.csv(res, "results/03_other_distributions.csv", row.names = FALSE)
saveRDS(res, "results/03_other_distributions.rds")

mc_se <- sqrt(alpha * (1 - alpha) / B)

# ---- Table: the points ON the curve -----------------------------------
cat("\nPoints on the predicted curve (both tails should be near 0.05):\n")
oc <- res[res$on_curve, c("setting", "sd_ratio", "skew_i", "skew_j",
                          "upper_sim", "lower_sim", "gap", "se_gap", "two_sided_sim")]
print(format(oc, digits = 3), row.names = FALSE)

# ---- Accuracy of the formula by size of gamma_D -----------------------
res$abs_gD <- abs(res$gamma_D)
res$band   <- cut(res$abs_gD, c(-Inf, 0.1, 0.25, 0.4, Inf),
                  labels = c("|gD| <= 0.10", "0.10-0.25", "0.25-0.40", "> 0.40"))
err_liberal <- with(res, ifelse(gamma_D >= 0, lower_sim - lower_pred, upper_sim - upper_pred))
err_conserv <- with(res, ifelse(gamma_D >= 0, upper_sim - upper_pred, lower_sim - lower_pred))
acc <- aggregate(cbind(liberal_tail = abs(err_liberal),
                       conservative_tail = abs(err_conserv)) ~ band,
                 data = res, FUN = max)
cat("\nLargest |simulated - predicted| by size of |gamma_D|:\n")
print(format(acc, digits = 3), row.names = FALSE)

# ---- Figure 1: one panel per setting ----------------------------------
png("figures/03_other_distributions.png", width = 2800, height = 1400, res = 200)
par(mfrow = c(2, 4), mar = c(4.2, 4.2, 3, 0.8))
for (nm in names(settings)) {
  sub <- res[res$setting == nm, ]
  yl  <- range(c(sub$upper_sim, sub$lower_sim, sub$upper_pred, sub$lower_pred, alpha))
  plot(sub$sd_ratio, sub$upper_sim, log = "x", ylim = yl, pch = 16, col = "steelblue",
       xlab = expression(sigma[i] / sigma[j]), ylab = "One-sided error",
       main = nm, cex.main = 0.9)
  lines(sub$sd_ratio, sub$upper_pred, col = "steelblue", lwd = 2)
  points(sub$sd_ratio, sub$lower_sim, pch = 17, col = "firebrick")
  lines(sub$sd_ratio, sub$lower_pred, col = "firebrick", lwd = 2)
  abline(h = alpha, lty = 2)
  abline(h = alpha + c(-2, 2) * mc_se, lty = 3, col = "grey50")
  rc <- curve_sd_ratio_general(n_i, n_j, sub$skew_i[1], sub$skew_j[1])
  if (!is.na(rc)) abline(v = rc, col = "darkgreen", lwd = 1.5)
}
dev.off()

# ---- Figure 2: calibration, coloured by |gamma_D| ----------------------
png("figures/03_calibration.png", width = 1300, height = 1200, res = 200)
pal  <- c("darkgreen", "steelblue", "orange", "firebrick")
pred <- c(res$upper_pred, res$lower_pred)
sim  <- c(res$upper_sim,  res$lower_sim)
bcol <- pal[as.integer(c(res$band, res$band))]
plot(pred, sim, pch = 16, col = bcol,
     xlab = "Predicted one-sided error (Theorem 1)", ylab = "Simulated one-sided error",
     main = "Calibration across distributions")
abline(0, 1, lwd = 2)
legend("topleft", bty = "n", pch = 16, col = pal, legend = levels(res$band),
       title = "|gamma_D|")
dev.off()

cat("\nDone. Table in results/03_other_distributions.csv,",
    "figures in figures/03_other_distributions.png and figures/03_calibration.png\n")
