## =====================================================================
## 09b_redraw_S3_figure.R
## Redraws Figure S3.2 (predicted vs resampled one-sided rates, by design)
## from results/09_S3_Salaries_pairs.csv, written by script 09, without
## rerunning the simulation. Base R only; takes a few seconds.
##
## Run from the project folder:  Rscript scripts/09b_redraw_S3_figure.R
## Output: figures/09_S3_Salaries_pred_vs_sim.png
## =====================================================================

pr <- read.csv("results/09_S3_Salaries_pairs.csv")

lab_d <- c(balanced = "Balanced", positive = "Positive pairing",
           negative = "Negative pairing", rule = "Rule, minimum 5",
           rule_min10 = "Rule, minimum 10")
pch_d <- c(balanced = 1, positive = 2, negative = 16, rule = 4, rule_min10 = 15)
col_d <- c(balanced = "grey35", positive = "grey35", negative = "#c0392b",
           rule = "#1f5fa8", rule_min10 = "#1f5fa8")

x  <- c(pr$pred_upper_.05, pr$pred_lower_.05)
yv <- c(pr$sim_upper_.05,  pr$sim_lower_.05)
dz <- rep(pr$design, 2)
lim <- range(c(x, yv)) + c(-0.004, 0.004)

png("figures/09_S3_Salaries_pred_vs_sim.png",
    width = 3.5, height = 3.4, units = "in", res = 400, pointsize = 9)
par(mar = c(3.6, 3.8, 0.6, 0.6), mgp = c(2.3, 0.6, 0), las = 1, tcl = -0.3)
plot(NA, xlim = lim, ylim = lim, asp = 1, bty = "l",
     xlab = "Predicted one-sided rate (first order)",
     ylab = "Resampled one-sided rate", cex.axis = 0.85)
abline(h = 0.05, v = 0.05, col = "grey80", lwd = 0.8)
abline(0, 1, lty = 2, col = "grey30")
points(x, yv, pch = pch_d[dz], col = col_d[dz], cex = 1.0, lwd = 1.1)
legend("topleft", legend = lab_d, pch = pch_d, col = col_d, bty = "n",
       cex = 0.85, pt.lwd = 1.1, inset = c(0.01, 0))
dev.off()
cat("Saved figures/09_S3_Salaries_pred_vs_sim.png\n")
