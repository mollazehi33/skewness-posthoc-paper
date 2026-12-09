# =============================================================
# scripts/04_prediction_accuracy.R
# How accurate are the first-order (Theorem 1) and second-order
# (Xu et al., 2009) predictions, by alpha and parent distribution?
# And does Xu's corrected statistic h(Tw) fix the one-sided rates?
# No simulation: reads results/03b_alpha_levels.csv.
#
# Run:  source("scripts/04_prediction_accuracy.R")
# =============================================================

res <- read.csv("results/03b_alpha_levels.csv")

# Predictions use the normal critical value, so compare them with the
# Welch statistic referred to z ("welch_z"). The Welch test as used in
# practice ("welch_t") is shown for reference.
z <- res[res$method == "welch_z", ]
z$err1_upper <- z$upper - z$pred1_upper
z$err1_lower <- z$lower - z$pred1_lower
z$err2_upper <- z$upper - z$pred2_upper
z$err2_lower <- z$lower - z$pred2_lower

acc <- aggregate(cbind(abs(err1_upper), abs(err1_lower),
                       abs(err2_upper), abs(err2_lower)) ~ dist_i + alpha,
                 data = z, FUN = max)
names(acc)[3:6] <- c("max_err_1st_upper", "max_err_1st_lower",
                     "max_err_2nd_upper", "max_err_2nd_lower")
cat("Largest absolute prediction error (Welch with z), by parent and alpha:\n")
print(format(acc, digits = 3), row.names = FALSE)

# Largest one-sided rate for each method: does h(Tw) control it?
worst <- aggregate(cbind(upper, lower) ~ method + dist_i + alpha, data = res, FUN = max)
worst$worst_one_sided <- pmax(worst$upper, worst$lower)
cat("\nLargest one-sided rejection rate, by method, parent and alpha:\n")
print(format(worst[order(worst$alpha, worst$dist_i, worst$method),
                   c("alpha", "dist_i", "method", "worst_one_sided")], digits = 3),
      row.names = FALSE)

write.csv(acc,   "results/04_prediction_accuracy.csv", row.names = FALSE)
write.csv(worst, "results/04_worst_one_sided.csv",     row.names = FALSE)

# Figure: observed vs predicted lower-tail rate, alpha = 0.05
png("figures/04_prediction_accuracy.png", width = 2000, height = 950, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
s <- z[z$alpha == 0.05, ]
lim <- range(c(s$lower, s$pred1_lower, s$pred2_lower))
plot(s$pred1_lower, s$lower, pch = 16, col = adjustcolor("steelblue", 0.6),
     xlim = lim, ylim = lim, xlab = "Predicted (first order)", ylab = "Simulated",
     main = "Lower tail, first order")
abline(0, 1, lty = 2)
plot(s$pred2_lower, s$lower, pch = 16, col = adjustcolor("firebrick", 0.6),
     xlim = lim, ylim = lim, xlab = "Predicted (second order, Xu)", ylab = "Simulated",
     main = "Lower tail, second order")
abline(0, 1, lty = 2)
dev.off()
cat("\nSaved results/04_prediction_accuracy.csv, results/04_worst_one_sided.csv",
    "and figures/04_prediction_accuracy.png\n")
