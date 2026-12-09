# =============================================================
# scripts/07_studyD_predictions.R
# Compares the Study D directional imbalances with the first-order
# predictions of Appendix C (Propositions 2.2 and 2.3).
#
#   fw_imbalance   : all pairs, Games-Howell, orientation (i, j), i < j
#   ctrl_imbalance : many-to-one, Bonferroni-Welch, orientation
#                    (treatment - control)
#
# Prediction uses fixed critical values evaluated at the population
# Welch df (Games-Howell: qtukey(1 - alpha, k, df)/sqrt(2);
# many-to-one: qt(1 - alpha/(k - 1), df)). The simulation used
# estimated df; the difference is of smaller order than n^(-1/2).
#
# Needs: results/05_gh_study_family.csv from scripts/05_gh_study.R
# Run:   source("scripts/07_studyD_predictions.R")     (about 2-5 minutes)
# Out:   results/07_studyD_predictions.csv
#        figures/07_studyD_pred_vs_sim.png
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/gh_sim.R")
source("R/dir_predict.R")

check_dir_predict()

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
  out[[length(out) + 1]] <- data.frame(design = d$name, multiplier = m, alpha = a,
    pred_allpairs = pa[["pred"]], mcse_allpairs = pa[["mc_se"]],
    pred_ctrl = pm[["pred"]], mcse_ctrl = pm[["mc_se"]])
  cat(sprintf("  %-22s x%d alpha=%.2f  all pairs %+.5f   many-to-one %+.5f\n",
              d$name, m, a, pa[["pred"]], pm[["pred"]]))
}
pred <- do.call(rbind, out)

sim <- read.csv("results/05_gh_study_family.csv")
sim$se_ctrl <- sqrt(((sim$ctrl_upper + sim$ctrl_lower) - sim$ctrl_imbalance^2) / sim$B)
sim$alpha <- round(sim$alpha, 4); pred$alpha <- round(pred$alpha, 4)
res <- merge(sim[, c("design", "multiplier", "alpha", "ns", "fw_imbalance", "se_fw_imbalance",
                     "ctrl_imbalance", "se_ctrl")],
             pred, by = c("design", "multiplier", "alpha"))
res$z_allpairs <- (res$fw_imbalance - res$pred_allpairs) / res$se_fw_imbalance
res$z_ctrl     <- (res$ctrl_imbalance - res$pred_ctrl) / res$se_ctrl
res <- res[order(res$alpha, res$design, res$multiplier), ]
write.csv(res, "results/07_studyD_predictions.csv", row.names = FALSE)

cat("\nalpha = 0.05: simulated vs predicted directional imbalance\n")
print(format(res[res$alpha == 0.05, c("design", "multiplier", "fw_imbalance", "pred_allpairs",
                                      "z_allpairs", "ctrl_imbalance", "pred_ctrl", "z_ctrl")],
             digits = 3), row.names = FALSE)
cat(sprintf("\nShare of cells with |z| < 2: all pairs %.0f%%, many-to-one %.0f%%\n",
            100 * mean(abs(res$z_allpairs) < 2), 100 * mean(abs(res$z_ctrl) < 2)))

png("figures/07_studyD_pred_vs_sim.png", width = 2000, height = 950, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (fam in c("allpairs", "ctrl")) {
  s  <- if (fam == "allpairs") res$fw_imbalance else res$ctrl_imbalance
  se <- if (fam == "allpairs") res$se_fw_imbalance else res$se_ctrl
  p  <- if (fam == "allpairs") res$pred_allpairs else res$pred_ctrl
  lim <- range(c(s - 2 * se, s + 2 * se, p))
  plot(p, s, xlim = lim, ylim = lim, pch = c(16, 1)[match(res$alpha, c(0.05, 0.01))],
       col = c("firebrick", "darkorange", "steelblue")[match(res$multiplier, c(1, 2, 4))],
       xlab = "Predicted imbalance (Appendix C)", ylab = "Simulated imbalance (Study D)",
       main = if (fam == "allpairs") "All pairs (Games-Howell)" else "Many-to-one")
  arrows(p, s - 2 * se, p, s + 2 * se, angle = 90, code = 3, length = 0.02, col = "grey50")
  abline(0, 1, lty = 2); abline(h = 0, v = 0, col = "grey80")
  legend("topleft", bty = "n", cex = 0.7,
         legend = c("x1", "x2", "x4", "alpha .05", "alpha .01"),
         col = c("firebrick", "darkorange", "steelblue", "black", "black"),
         pch = c(15, 15, 15, 16, 1))
}
dev.off()
cat("\nSaved results/07_studyD_predictions.csv and figures/07_studyD_pred_vs_sim.png\n")
