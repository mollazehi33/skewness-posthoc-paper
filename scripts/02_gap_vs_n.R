# =============================================================
# scripts/02_gap_vs_n.R
# Check 2: ON the robustness curve, how fast do the remaining
# errors shrink as the group sizes grow?
#
#   gap    = upper tail - lower tail   (expected to shrink like n^(-3/2))
#   offset = mean of the two tails - alpha (expected to shrink like n^(-1))
#
# Run:  source("scripts/02_gap_vs_n.R")
# Time: roughly 5-15 minutes (B = 1e6 per cell, 9 cells).
# =============================================================

source("R/functions.R")
source("R/functions2.R")
set.seed(20261206)

alpha <- 0.05
B     <- 1e6                         # needed: the gaps are small
dist  <- list(family = "lognormal", par = 0.5)
g     <- dist_skew(dist)

base_designs <- list(c(10, 40), c(10, 20), c(20, 20))
multipliers  <- c(1, 2, 4)           # group sizes x1, x2, x4

results <- list()
for (d in base_designs) {
  for (m in multipliers) {
    n_i <- m * d[1]; n_j <- m * d[2]
    r   <- curve_sd_ratio(n_i, n_j)  # same shape -> (n_i/n_j)^(2/3)
    cat(sprintf("Design (%d, %d), multiplier %d -> n = (%d, %d) ... ",
                d[1], d[2], m, n_i, n_j))
    t0 <- Sys.time()
    cell <- sim_cell_general(n_i, n_j, sd_i = r, sd_j = 1,
                             dist_i = dist, B = B, alpha = alpha)
    cell$design <- sprintf("(%d, %d)", d[1], d[2])
    cell$multiplier <- m
    results[[length(results) + 1]] <- cell
    cat(sprintf("%.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}
res <- do.call(rbind, results)

write.csv(res, "results/02_gap_vs_n.csv", row.names = FALSE)
saveRDS(res, "results/02_gap_vs_n.rds")

# ---- Table --------------------------------------------------------
show <- res[, c("design", "multiplier", "n_i", "n_j", "upper_sim", "lower_sim",
                "gap", "se_gap", "offset", "se_offset", "two_sided_sim")]
print(format(show, digits = 3), row.names = FALSE)

# ---- Slopes on the log-log scale -----------------------------------
# Only meaningful where the value is clearly bigger than its noise.
cat("\nEstimated slopes of log|value| against log(n) (by design):\n")
for (des in unique(res$design)) {
  sub <- res[res$design == des, ]
  ok_gap <- abs(sub$gap)    > 2 * sub$se_gap
  ok_off <- abs(sub$offset) > 2 * sub$se_offset
  sg <- if (sum(ok_gap) >= 2)
          coef(lm(log(abs(gap)) ~ log(multiplier), data = sub[ok_gap, ]))[2] else NA
  so <- if (sum(ok_off) >= 2)
          coef(lm(log(abs(offset)) ~ log(multiplier), data = sub[ok_off, ]))[2] else NA
  cat(sprintf("  %s: gap slope = %s (expected about -1.5),  offset slope = %s (expected about -1)\n",
              des,
              ifelse(is.na(sg), "too small to measure", sprintf("%.2f", sg)),
              ifelse(is.na(so), "too small to measure", sprintf("%.2f", so))))
}

# ---- Figure --------------------------------------------------------
png("figures/02_gap_vs_n.png", width = 2000, height = 900, res = 200)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
cols <- c("steelblue", "firebrick", "darkgreen")
for (what in c("offset", "gap")) {
  se_col <- paste0("se_", what)
  yv <- abs(res[[what]])
  yv[yv == 0] <- NA
  plot(NA, xlim = range(res$multiplier), ylim = range(c(yv, 2 * res[[se_col]]), na.rm = TRUE),
       log = "xy", xlab = "Multiplier of group sizes (log scale)",
       ylab = sprintf("|%s| (log scale)", what),
       main = if (what == "offset") "Common offset of both tails" else "Gap between the tails")
  for (k in seq_along(base_designs)) {
    des <- sprintf("(%d, %d)", base_designs[[k]][1], base_designs[[k]][2])
    sub <- res[res$design == des, ]
    clear <- abs(sub[[what]]) > 2 * sub[[se_col]]
    lines(sub$multiplier, abs(sub[[what]]), col = cols[k], lwd = 2)
    points(sub$multiplier, abs(sub[[what]]), col = cols[k],
           pch = ifelse(clear, 16, 1), cex = 1.3)          # hollow = within noise
    lines(sub$multiplier, 2 * sub[[se_col]], col = cols[k], lty = 3)
  }
  # reference slope through the first point of the first design
  ref_slope <- if (what == "offset") -1 else -1.5
  y0 <- abs(res[[what]][res$design == "(10, 40)" & res$multiplier == 1])
  if (y0 > 0) lines(multipliers, y0 * multipliers^ref_slope, lty = 2, col = "black")
  legend("bottomleft", bty = "n", cex = 0.75,
         legend = c(sapply(base_designs, function(d) sprintf("(%d, %d)", d[1], d[2])),
                    sprintf("reference slope %s", ref_slope), "2 x Monte Carlo SE",
                    "hollow point = within noise"),
         col = c(cols, "black", "grey40", "black"),
         lty = c(1, 1, 1, 2, 3, NA), pch = c(16, 16, 16, NA, NA, 1), lwd = 2)
}
dev.off()

cat("\nDone. Table in results/02_gap_vs_n.csv, figure in figures/02_gap_vs_n.png\n")
