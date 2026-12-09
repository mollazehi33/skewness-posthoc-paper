## =====================================================================
## 08_airquality_example.R
## Real-data illustration: ozone by month (datasets::airquality)
##
## Part 1  Descriptive statistics by month (n, mean, SD, skewness)
## Part 2  Pairwise screening, as in the Practical Guidance section:
##         design factor delta_ij, design-based gamma_D = gamma * delta_ij,
##         plug-in estimate of gamma_D, predicted one-sided rates,
##         Bradley flags, and the conclusion that is at risk
## Part 3  Games-Howell procedure and Welch tests on the observed data
## Part 4  Resampling check: each month's centred data are treated as a
##         population; samples of the observed sizes are drawn under the
##         null, and actual error rates are compared with the predictions
## Part 5  Allocation rule n_g proportional to sigma_g^(3/2) |gamma_g|^(1/2)
##
## Base R only. Run from the project folder: Rscript scripts/08_airquality_example.R
## Outputs: results/08_*.csv and figures/08_*.png. Paste the console output back.
## =====================================================================

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

alpha  <- 0.05          # familywise / two-sided level
R_boot <- 20000         # resampling replicates in Part 4
B_ci   <- 5000          # bootstrap replicates for skewness intervals
set.seed(20261209)

## ---------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------
aq <- subset(airquality, !is.na(Ozone))
aq$Month <- factor(aq$Month, levels = 5:9,
                   labels = c("May", "June", "July", "August", "September"))
grp <- split(aq$Ozone, aq$Month)
k   <- length(grp)
cat("Observations used:", nrow(aq), "of", nrow(airquality),
    "(days with missing ozone removed)\n\n")

## ---------------------------------------------------------------------
## Helper functions
## ---------------------------------------------------------------------
## unbiased third cumulant (k-statistic), as in the Guidance section
k3hat <- function(x) {
  n <- length(x); n / ((n - 1) * (n - 2)) * sum((x - mean(x))^3)
}
## sample skewness G1 = k3 / s^3
G1 <- function(x) k3hat(x) / sd(x)^3
## first-order coefficient c_alpha for a one-sided test at level a
c_alpha <- function(a) { z <- qnorm(1 - a); (2 * z^2 + 1) * dnorm(z) / 6 }
## Welch statistic and Welch-Satterthwaite df, oriented as group i minus group j
welch <- function(xi, xj) {
  vi <- var(xi) / length(xi); vj <- var(xj) / length(xj)
  t  <- (mean(xi) - mean(xj)) / sqrt(vi + vj)
  df <- (vi + vj)^2 / (vi^2 / (length(xi) - 1) + vj^2 / (length(xj) - 1))
  c(t = t, df = df)
}

## ---------------------------------------------------------------------
## Part 1: descriptives
## ---------------------------------------------------------------------
boot_skew <- function(x) {
  b <- replicate(B_ci, G1(sample(x, replace = TRUE)))
  quantile(b, c(0.025, 0.975))
}
desc <- do.call(rbind, lapply(names(grp), function(g) {
  x <- grp[[g]]; ci <- boot_skew(x)
  data.frame(month = g, n = length(x), mean = mean(x), median = median(x),
             sd = sd(x), skewness_G1 = G1(x), skew_lo = ci[1], skew_hi = ci[2],
             k3hat = k3hat(x), row.names = NULL)
}))
cat("Part 1. Ozone (ppb) by month\n")
print(format(desc, digits = 3), row.names = FALSE)
write.csv(desc, "results/08_airquality_descriptives.csv", row.names = FALSE)

png("figures/08_airquality_boxplot.png", width = 1800, height = 1200, res = 250)
boxplot(Ozone ~ Month, data = aq, ylab = "Ozone (ppb)", xlab = "Month",
        col = "grey90", main = "")
stripchart(Ozone ~ Month, data = aq, vertical = TRUE, method = "jitter",
           pch = 16, cex = 0.5, col = "grey30", add = TRUE)
dev.off()

## ---------------------------------------------------------------------
## Part 2: pairwise screening
## ---------------------------------------------------------------------
pairs   <- t(combn(k, 2))
gam_rng <- c(0.5, 1, 2)                     # plausible common skewness range
ca05 <- c_alpha(0.05); ca025 <- c_alpha(0.025)
thr_stringent <- 0.1 * 0.05 / ca05          # Bradley stringent, one-sided .05
thr_liberal   <- 0.5 * 0.05 / ca05          # Bradley liberal,   one-sided .05

## Games-Howell critical value for each pair (per-pair Welch df)
gh_p <- function(t, df) ptukey(abs(t) * sqrt(2), nmeans = k, df = df,
                               lower.tail = FALSE)

scr <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(r) {
  i <- pairs[r, 1]; j <- pairs[r, 2]
  xi <- grp[[i]]; xj <- grp[[j]]
  ni <- length(xi); nj <- length(xj); si <- sd(xi); sj <- sd(xj)
  S  <- sqrt(si^2 / ni + sj^2 / nj)
  delta  <- (si^3 / ni^2 - sj^3 / nj^2) / S^3           # design factor
  gDhat  <- (k3hat(xi) / ni^2 - k3hat(xj) / nj^2) / S^3  # plug-in estimate
  w <- welch(xi, xj)
  p_welch <- 2 * pt(-abs(w["t"]), w["df"])
  p_gh    <- gh_p(w["t"], w["df"])
  ## predicted one-sided rates at .025 per tail (two-sided .05), plug-in gamma_D
  up  <- 0.025 - ca025 * gDhat
  low <- 0.025 + ca025 * gDhat
  flag <- ifelse(abs(gDhat) > thr_liberal, "liberal",
          ifelse(abs(gDhat) > thr_stringent, "stringent", "none"))
  ## T > c supports "mean_i > mean_j"; its rate is alpha - c*gamma_D,
  ## so gamma_D < 0 inflates that conclusion and gamma_D > 0 the reverse one.
  risk <- ifelse(gDhat < 0, paste(names(grp)[i], ">", names(grp)[j]),
                            paste(names(grp)[i], "<", names(grp)[j]))
  data.frame(pair = paste(names(grp)[i], "-", names(grp)[j]),
             n_i = ni, n_j = nj, sd_ratio = si / sj, delta_ij = delta,
             gD_design_g0.5 = gam_rng[1] * delta,
             gD_design_g1   = gam_rng[2] * delta,
             gD_design_g2   = gam_rng[3] * delta,
             gD_hat = gDhat, flag_hat = flag,
             pred_upper_.025 = up, pred_lower_.025 = low,
             conclusion_at_risk = risk,
             mean_diff = mean(xi) - mean(xj), t = w["t"], df = w["df"],
             p_welch = p_welch, p_gh = p_gh,
             gh_significant = p_gh < alpha, row.names = NULL)
}))
cat("\nPart 2-3. Pairwise screening and Games-Howell results\n")
cat(sprintf("c_.05 = %.4f, c_.025 = %.4f; flag thresholds |gamma_D| > %.4f (stringent), > %.4f (liberal)\n",
            ca05, ca025, thr_stringent, thr_liberal))
print(format(scr[, c("pair", "n_i", "n_j", "sd_ratio", "delta_ij", "gD_design_g1",
                     "gD_hat", "flag_hat", "pred_upper_.025", "pred_lower_.025",
                     "conclusion_at_risk")], digits = 3), row.names = FALSE)
cat("\n")
print(format(scr[, c("pair", "mean_diff", "t", "df", "p_welch", "p_gh",
                     "gh_significant")], digits = 3), row.names = FALSE)
write.csv(scr, "results/08_airquality_pairwise.csv", row.names = FALSE)

## ---------------------------------------------------------------------
## Part 4: resampling check (each month = a population)
## ---------------------------------------------------------------------
## Population = centred observed values of each month (null: equal means).
## Population moments use divisor n, so gamma_D below is exact for this
## resampling world. The empirical distributions are discrete; this is an
## illustration of the predictions on real shapes, not a test of Theorem 1.
pop  <- lapply(grp, function(x) x - mean(x))
ns   <- sapply(grp, length)
pvar <- sapply(pop, function(x) mean(x^2))
pk3  <- sapply(pop, function(x) mean(x^3))
gD_pop <- apply(pairs, 1, function(p) {
  i <- p[1]; j <- p[2]
  W <- pvar[i] / ns[i] + pvar[j] / ns[j]
  (pk3[i] / ns[i]^2 - pk3[j] / ns[j]^2) / W^1.5
})

npair <- nrow(pairs)
up025 <- lo025 <- up05 <- lo05 <- gh_up <- gh_lo <- matrix(FALSE, R_boot, npair)
for (b in seq_len(R_boot)) {
  smp <- lapply(seq_len(k), function(g) sample(pop[[g]], ns[g], replace = TRUE))
  for (r in seq_len(npair)) {
    w  <- welch(smp[[pairs[r, 1]]], smp[[pairs[r, 2]]])
    if (!is.finite(w["t"])) next
    c1 <- qt(0.975, w["df"]); c2 <- qt(0.95, w["df"])
    up025[b, r] <- w["t"] >  c1; lo025[b, r] <- w["t"] < -c1
    up05[b, r]  <- w["t"] >  c2; lo05[b, r]  <- w["t"] < -c2
    ## the Games-Howell critical value exceeds qt(.975, df), so qtukey
    ## (slow) is needed only when the two-sided t test rejects
    if (up025[b, r] || lo025[b, r]) {
      cg <- qtukey(1 - alpha, k, w["df"]) / sqrt(2)
      gh_up[b, r] <- w["t"] >  cg; gh_lo[b, r] <- w["t"] < -cg
    }
  }
  if (b %% 5000 == 0) cat("  resampling replicate", b, "of", R_boot, "\n")
}
mc <- function(p) sqrt(p * (1 - p) / R_boot)
chk <- data.frame(
  pair = scr$pair, gD_pop = gD_pop,
  pred_upper_.05 = 0.05 - ca05 * gD_pop, sim_upper_.05 = colMeans(up05),
  pred_lower_.05 = 0.05 + ca05 * gD_pop, sim_lower_.05 = colMeans(lo05),
  pred_upper_.025 = 0.025 - ca025 * gD_pop, sim_upper_.025 = colMeans(up025),
  pred_lower_.025 = 0.025 + ca025 * gD_pop, sim_lower_.025 = colMeans(lo025),
  sim_two_sided_.05 = colMeans(up025 | lo025),
  mc_se_max = mc(0.15), row.names = NULL)
cat("\nPart 4. Resampling check: predicted (first order) vs actual one-sided rates\n")
print(format(chk, digits = 3), row.names = FALSE)
write.csv(chk, "results/08_airquality_resampling_pairs.csv", row.names = FALSE)

any_up <- rowSums(gh_up) > 0; any_lo <- rowSums(gh_lo) > 0
fam <- data.frame(
  familywise_error_GH = mean(any_up | any_lo),
  P_any_upper_claim   = mean(any_up),   # some earlier month declared higher
  P_any_lower_claim   = mean(any_lo),   # some earlier month declared lower
  directional_imbalance = mean(any_up) - mean(any_lo),
  mc_se = mc(mean(any_up | any_lo)), R = R_boot)
cat("\nGames-Howell family (all 10 pairs, nominal", alpha, ")\n")
print(format(fam, digits = 4), row.names = FALSE)
write.csv(fam, "results/08_airquality_resampling_family.csv", row.names = FALSE)

png("figures/08_airquality_pred_vs_sim.png", width = 1600, height = 1600, res = 250)
pr <- c(chk$pred_upper_.05, chk$pred_lower_.05)
sm <- c(chk$sim_upper_.05,  chk$sim_lower_.05)
lim <- range(c(pr, sm, 0, 0.1))
plot(pr, sm, xlim = lim, ylim = lim, pch = rep(c(1, 16), each = npair),
     xlab = "Predicted one-sided rate (first order)",
     ylab = "Resampled one-sided rate", main = "")
abline(0, 1, lty = 2); abline(h = 0.05, v = 0.05, col = "grey70")
legend("topleft", c("Upper tail", "Lower tail"), pch = c(1, 16), bty = "n")
dev.off()

## ---------------------------------------------------------------------
## Part 5: allocation rule for the same total sample size
## ---------------------------------------------------------------------
N  <- sum(ns)
wt <- desc$sd^1.5 * abs(desc$skewness_G1)^0.5
n_alloc <- pmax(5, round(N * wt / sum(wt)))
gD_alloc <- function(nn) apply(pairs, 1, function(p) {
  i <- p[1]; j <- p[2]
  S <- sqrt(desc$sd[i]^2 / nn[i] + desc$sd[j]^2 / nn[j])
  (desc$k3hat[i] / nn[i]^2 - desc$k3hat[j] / nn[j]^2) / S^3
})
alloc <- data.frame(month = desc$month, n_observed = ns, n_rule = n_alloc)
cmp <- data.frame(pair = scr$pair, gD_observed_design = gD_alloc(ns),
                  gD_rule_design = gD_alloc(n_alloc))
cat("\nPart 5. Allocation rule for N =", N, "\n")
print(alloc, row.names = FALSE)
print(format(cmp, digits = 3), row.names = FALSE)
cat(sprintf("max |gamma_D|: observed design %.3f, rule %.3f\n",
            max(abs(cmp$gD_observed_design)), max(abs(cmp$gD_rule_design))))
write.csv(merge(alloc, desc[, c("month", "sd", "skewness_G1")]),
          "results/08_airquality_allocation.csv", row.names = FALSE)
write.csv(cmp, "results/08_airquality_allocation_pairs.csv", row.names = FALSE)

cat("\n"); print(sessionInfo()$R.version$version.string)
