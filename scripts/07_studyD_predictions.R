# =============================================================
# scripts/07_studyD_predictions.R
# Compares the Study D results with the theory.
#
# 1. Directional imbalance: first-order predictions of Appendix C
#    (Propositions 2.2 and 2.3) against the simulated imbalance
#      - with FIXED thresholds at the population df (what the
#        propositions cover: the comparison that tests the theory), and
#      - with ESTIMATED df (the procedures as used in practice).
#      fw_imbalance   : all pairs, Games-Howell, orientation (i, j), i < j
#      ctrl_imbalance : many-to-one, Bonferroni-Welch, orientation
#                       (treatment - control)
#    Predictions use the same fixed critical values as the fixed-threshold
#    simulation (Games-Howell: qtukey(1 - alpha, k, df)/sqrt(2);
#    many-to-one: qt(1 - alpha/(k - 1), df), df at the population variances).
# 2. Two-sided familywise error of Games-Howell against the Gaussian
#    benchmarks of Proposition 2.1 (R/gaussian_limit.R): the Gaussian
#    probability at the fixed thresholds (for the fixed-threshold
#    simulation) and at the limiting threshold (the large-sample limit).
#
# Needs: results/05_gh_study_family.csv from scripts/05_gh_study.R
#        (the version that records fixed thresholds)
# Run:   source("scripts/07_studyD_predictions.R")     (about 3-8 minutes)
# Out:   results/07_studyD_predictions.csv
#        figures/07_studyD_pred_vs_sim.png
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/gh_sim.R")
source("R/dir_predict.R")
source("R/gaussian_limit.R")

check_dir_predict()
check_gaussian_fwe()

g1   <- list(family = "gamma",     par = 1)
g4   <- list(family = "gamma",     par = 4)
ln05 <- list(family = "lognormal", par = 0.5)
designs <- list(   # identical to scripts/05_gh_study.R
  list(name = "k3_balanced_identical", ns = c(20, 20, 20), sds = c(1, 1, 1),  dists = list(g1, g1, g1)),
  list(name = "k3_equal_n_hetero",     ns = c(20, 20, 20), sds = c(1, 2, 4),  dists = list(g1, g1, g1)),
  list(name = "k3_curve",              ns = c(10, 20, 40), sds = "curve",     dists = list(g1, g1, g1)),
  list(name = "k3_negative_pairing",   ns = c(10, 20, 40), sds = c(4, 2, 1),  dists = list(g1, g1, g1)),
  list(name = "k3_mixed_curve",        ns = c(10, 20, 40), sds = "curve",     dists = list(ln05, g1, g4)),
  list(name = "k4_curve",              ns = c(10, 20, 30, 40), sds = "curve", dists = list(g1, g1, g1, g1)),
  list(name = "k4_equal_n_hetero",     ns = c(20, 20, 20, 20), sds = c(1, 1.5, 2, 3), dists = list(g1, g1, g1, g1))
)
multipliers <- c(1, 2, 4); alphas <- c(0.01, 0.05); control <- 1

out <- list()
for (d in designs) for (m in multipliers) for (a in alphas) {
  ns   <- m * d$ns
  sds  <- if (identical(d$sds, "curve")) on_curve_sds(ns, d$dists) else d$sds
  gams <- sapply(d$dists, dist_skew)
  k    <- length(ns)
  # all pairs, Games-Howell
  ap   <- t(combn(k, 2))
  c_gh <- apply(ap, 1, function(p) qtukey(1 - a, k, pop_df(ns, sds, p[1], p[2])) / sqrt(2))
  pa   <- predict_dir(ns, sds, gams, ap, c_gh)
  # many-to-one, treatment minus control
  mo   <- cbind(setdiff(seq_len(k), control), control)
  c_mo <- apply(mo, 1, function(p) qt(1 - a / (k - 1), pop_df(ns, sds, p[1], p[2])))
  pm   <- predict_dir(ns, sds, gams, mo, c_mo)
  gl   <- gaussian_fwe(ns, sds, a)                 # at the limiting threshold
  gf   <- gaussian_fwe_crit(ns, sds, c_gh)          # at the fixed thresholds
  out[[length(out) + 1]] <- data.frame(design = d$name, multiplier = m, alpha = a,
    pred_allpairs = pa[["pred"]], mcse_allpairs = pa[["mc_se"]],
    pred_ctrl = pm[["pred"]], mcse_ctrl = pm[["mc_se"]],
    gauss_fwe = gl[["fwe"]], mcse_gauss = gl[["mc_se"]],
    gauss_fwe_fixed = gf[["fwe"]], mcse_gauss_fixed = gf[["mc_se"]])
  cat(sprintf("  %-22s x%d alpha=%.2f  all pairs %+.5f   many-to-one %+.5f\n",
              d$name, m, a, pa[["pred"]], pm[["pred"]]))
}
pred <- do.call(rbind, out)

sim <- read.csv("results/05_gh_study_family.csv")
if (!"fw_imbalance_fixed" %in% names(sim))
  stop("results/05_gh_study_family.csv has no fixed-threshold columns: rerun scripts/05_gh_study.R first.")
sim$alpha <- round(sim$alpha, 4); pred$alpha <- round(pred$alpha, 4)
keep <- c("design", "multiplier", "alpha", "ns",
          "fw_two", "se_fw_two", "fw_two_fixed",
          "fw_imbalance", "se_fw_imbalance", "fw_imbalance_fixed", "se_fw_imbalance_fixed",
          "ctrl_imbalance", "se_ctrl_imbalance", "ctrl_imbalance_fixed", "se_ctrl_imbalance_fixed")
res <- merge(sim[, keep], pred, by = c("design", "multiplier", "alpha"))

# z-scores of simulated minus predicted (Monte Carlo SEs of both combined)
zf <- function(s, p, se1, se2) (s - p) / sqrt(se1^2 + se2^2)
res$z_allpairs_fixed <- zf(res$fw_imbalance_fixed, res$pred_allpairs, res$se_fw_imbalance_fixed, res$mcse_allpairs)
res$z_allpairs_est   <- zf(res$fw_imbalance,       res$pred_allpairs, res$se_fw_imbalance,       res$mcse_allpairs)
res$z_ctrl_fixed     <- zf(res$ctrl_imbalance_fixed, res$pred_ctrl, res$se_ctrl_imbalance_fixed, res$mcse_ctrl)
res$z_ctrl_est       <- zf(res$ctrl_imbalance,       res$pred_ctrl, res$se_ctrl_imbalance,       res$mcse_ctrl)
res$fwe_excess_over_limit       <- res$fw_two       - res$gauss_fwe
res$fwe_fixed_excess_over_limit <- res$fw_two_fixed - res$gauss_fwe
# the benchmark of Proposition 2.1 for fixed thresholds: Gaussian at those thresholds
res$fwe_fixed_excess_over_gauss_fixed <- res$fw_two_fixed - res$gauss_fwe_fixed
res <- res[order(res$alpha, res$design, res$multiplier), ]
write.csv(res, "results/07_studyD_predictions.csv", row.names = FALSE)

r5 <- res[res$alpha == 0.05, ]
cat("\nalpha = 0.05: two-sided familywise error of Games-Howell and its Gaussian limit\n")
print(format(r5[, c("design", "multiplier", "fw_two", "fw_two_fixed", "gauss_fwe_fixed",
                    "gauss_fwe", "fwe_fixed_excess_over_gauss_fixed",
                    "fwe_excess_over_limit")], digits = 3), row.names = FALSE)
cat("\nalpha = 0.05: all-pairs imbalance, simulated (fixed / estimated df) vs predicted\n")
print(format(r5[, c("design", "multiplier", "fw_imbalance_fixed", "fw_imbalance",
                    "pred_allpairs", "se_fw_imbalance_fixed", "z_allpairs_fixed",
                    "z_allpairs_est")], digits = 3), row.names = FALSE)
cat("\nalpha = 0.05: many-to-one imbalance, simulated (fixed / estimated df) vs predicted\n")
print(format(r5[, c("design", "multiplier", "ctrl_imbalance_fixed", "ctrl_imbalance",
                    "pred_ctrl", "se_ctrl_imbalance_fixed", "z_ctrl_fixed",
                    "z_ctrl_est")], digits = 3), row.names = FALSE)
cat(sprintf("\nShare of cells with |z| < 2 (both alphas):\n  all pairs:   fixed %.0f%%, estimated %.0f%%\n  many-to-one: fixed %.0f%%, estimated %.0f%%\n",
            100 * mean(abs(res$z_allpairs_fixed) < 2), 100 * mean(abs(res$z_allpairs_est) < 2),
            100 * mean(abs(res$z_ctrl_fixed) < 2),     100 * mean(abs(res$z_ctrl_est) < 2)))
cat(sprintf("Range of Monte Carlo SEs of the imbalances: all pairs %.5f to %.5f; many-to-one %.5f to %.5f\n",
            min(res$se_fw_imbalance), max(res$se_fw_imbalance),
            min(res$se_ctrl_imbalance), max(res$se_ctrl_imbalance)))

# Figure 10: simulated vs predicted imbalance, fixed thresholds (filled)
# and estimated df (open), alpha = 0.05 (circles) and 0.01 (triangles)
png("figures/07_studyD_pred_vs_sim.png", width = 7.2, height = 3.6, units = "in",
    res = 400, pointsize = 9)
par(mfrow = c(1, 2), mar = c(3.8, 4.2, 2, 0.8), mgp = c(2.4, 0.6, 0), las = 1, tcl = -0.3)
cols <- c("#c0392b", "#e08e0b", "#1f5fa8")[match(res$multiplier, c(1, 2, 4))]
for (fam in c("allpairs", "ctrl")) {
  sf <- if (fam == "allpairs") res$fw_imbalance_fixed else res$ctrl_imbalance_fixed
  se <- if (fam == "allpairs") res$fw_imbalance       else res$ctrl_imbalance
  p  <- if (fam == "allpairs") res$pred_allpairs      else res$pred_ctrl
  lim <- range(c(sf, se, p))
  plot(NA, xlim = lim, ylim = lim, bty = "l",
       xlab = "Predicted imbalance (Appendix C)", ylab = "Simulated imbalance",
       main = if (fam == "allpairs") "All pairs (Games-Howell)" else "Many-to-one",
       font.main = 1, cex.main = 1)
  abline(h = 0, v = 0, col = "grey85"); abline(0, 1, lty = 2, col = "grey30")
  a05 <- res$alpha == 0.05
  points(p, se, pch = ifelse(a05, 1, 2),  col = cols, cex = 0.9)
  points(p, sf, pch = ifelse(a05, 16, 17), col = cols, cex = 0.9)
}
legend("topleft", bty = "n", cex = 0.8,
       legend = c("Fixed thresholds", "Estimated df", "Size x1", "Size x2", "Size x4",
                  "alpha = 0.05", "alpha = 0.01"),
       pch = c(16, 1, 15, 15, 15, 16, 17),
       col = c("grey20", "grey20", "#c0392b", "#e08e0b", "#1f5fa8", "grey20", "grey20"))
dev.off()
cat("\nSaved results/07_studyD_predictions.csv and figures/07_studyD_pred_vs_sim.png\n")
