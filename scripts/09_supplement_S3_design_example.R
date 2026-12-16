## =====================================================================
## 09_supplement_S3_design_example.R
## Supplementary Material S3: a real population, five sampling designs
##
## A real data set is treated as the population. Each group's values,
## centred at the group mean (so the null hypothesis holds exactly), are the
## population from which samples are drawn. The same total sample size is
## allocated in five ways:
##   balanced        equal group sizes
##   positive        larger groups for the more variable populations
##   negative        smaller groups for the more variable populations
##   rule            n_g proportional to sigma_g^(3/2) |gamma_g|^(1/2), minimum 5
##                   (a heuristic when the skewnesses differ in sign)
##   rule_min10      the same heuristic with a minimum of 10 per group
## For each design the script gives the population pairwise skewness
## coefficients gamma_D, the first-order predicted one-sided rates, and the
## resampled rates of the Welch tests and of the Games-Howell procedure
## (familywise error and directional imbalance).
##
## Choose the data set below. Run from the project folder:
##   Rscript scripts/09_supplement_S3_design_example.R
## Needs: carData (for "Salaries") or ggplot2 (for "diamonds").
## Outputs: results/09_S3_*.csv, figures/09_S3_*.png. Paste the console output back.
## =====================================================================

dataset <- "Salaries"   # "Salaries" (3 ranks) or "diamonds" (5 cut grades)
R_sim   <- 20000        # resampling replicates per design
alpha   <- 0.05
set.seed(20261210)

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

## ---------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------
if (dataset == "Salaries") {
  if (!requireNamespace("carData", quietly = TRUE))
    stop("Please install the carData package: install.packages('carData')")
  d <- carData::Salaries
  y <- d$salary / 1000                      # thousand US dollars
  g <- factor(d$rank, levels = c("AsstProf", "AssocProf", "Prof"))
  sizes <- c(10, 20, 30)                    # total N = 60
  unit <- "thousand US dollars"
} else if (dataset == "diamonds") {
  if (!requireNamespace("ggplot2", quietly = TRUE))
    stop("Please install the ggplot2 package: install.packages('ggplot2')")
  d <- ggplot2::diamonds
  y <- d$price / 1000                       # thousand US dollars
  g <- factor(as.character(d$cut),
              levels = c("Fair", "Good", "Very Good", "Premium", "Ideal"))
  sizes <- c(10, 15, 20, 25, 30)            # total N = 100
  unit <- "thousand US dollars"
} else stop("dataset must be 'Salaries' or 'diamonds'")

grp <- split(y, g)
k   <- length(grp)
N   <- sum(sizes)
pairs <- t(combn(k, 2))
npair <- nrow(pairs)
pair_names <- apply(pairs, 1, function(p) paste(names(grp)[p[1]], "-", names(grp)[p[2]]))

## ---------------------------------------------------------------------
## Population moments (divisor = population size)
## ---------------------------------------------------------------------
pop  <- lapply(grp, function(x) x - mean(x))
pmom <- do.call(rbind, lapply(names(grp), function(nm) {
  x <- grp[[nm]]; z <- x - mean(x)
  v <- mean(z^2); k3 <- mean(z^3); k4 <- mean(z^4) - 3 * v^2
  data.frame(group = nm, N_pop = length(x), mean = mean(x), sd = sqrt(v),
             skewness = k3 / v^1.5, excess_kurtosis = k4 / v^2, k3 = k3,
             row.names = NULL)
}))
cat("Data set:", dataset, "| groups:", k, "| unit:", unit, "\n\n")
cat("Population moments by group\n")
print(format(pmom, digits = 3), row.names = FALSE)
write.csv(pmom, paste0("results/09_S3_", dataset, "_population.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Designs (same total N)
## ---------------------------------------------------------------------
sd_rank <- rank(pmom$sd, ties.method = "first")     # 1 = least variable

## allocation n_g proportional to w_g with a minimum per group: groups below
## the minimum get exactly the minimum, the rest of N is shared among the
## others in proportion to w, and largest-remainder rounding keeps the
## total at exactly N
alloc_floor <- function(w, N, minimum) {
  k <- length(w); fixed <- rep(FALSE, k); n <- N * w / sum(w)
  repeat {
    low <- !fixed & n < minimum
    if (!any(low)) break
    fixed <- fixed | low
    n[fixed]  <- minimum
    n[!fixed] <- (N - minimum * sum(fixed)) * w[!fixed] / sum(w[!fixed])
  }
  r <- floor(n); short <- N - sum(r)
  if (short > 0) {
    ord <- order(n - r, decreasing = TRUE)
    r[ord[seq_len(short)]] <- r[ord[seq_len(short)]] + 1
  }
  r
}
## heuristic weights: |gamma_g| is used because the skewnesses differ in sign
## (Proposition 1(c)); the exact rule of Remark 5 needs same-sign skewnesses
w_rule <- pmom$sd^1.5 * abs(pmom$skewness)^0.5

designs <- list(
  balanced   = rep(round(N / k), k),
  positive   = sort(sizes)[sd_rank],                  # most variable gets largest n
  negative   = sort(sizes, decreasing = TRUE)[sd_rank],  # most variable gets smallest n
  rule       = alloc_floor(w_rule, N, 5),
  rule_min10 = alloc_floor(w_rule, N, 10)
)
stopifnot(all(sapply(designs, sum) == N))             # every design uses exactly N

alloc_tab <- data.frame(group = names(grp), do.call(cbind, designs))
cat("\nGroup sizes under each design (total N =", N, ")\n")
print(alloc_tab, row.names = FALSE)

## ---------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------
c_alpha <- function(a) { z <- qnorm(1 - a); (2 * z^2 + 1) * dnorm(z) / 6 }
gammaD <- function(ns) apply(pairs, 1, function(p) {
  i <- p[1]; j <- p[2]
  W <- pmom$sd[i]^2 / ns[i] + pmom$sd[j]^2 / ns[j]
  (pmom$k3[i] / ns[i]^2 - pmom$k3[j] / ns[j]^2) / W^1.5
})
welch <- function(xi, xj) {
  vi <- var(xi) / length(xi); vj <- var(xj) / length(xj)
  c(t = (mean(xi) - mean(xj)) / sqrt(vi + vj),
    df = (vi + vj)^2 / (vi^2 / (length(xi) - 1) + vj^2 / (length(xj) - 1)))
}
run_design <- function(ns) {
  up05 <- lo05 <- up025 <- lo025 <- gh_up <- gh_lo <- matrix(FALSE, R_sim, npair)
  for (b in seq_len(R_sim)) {
    smp <- lapply(seq_len(k), function(h) sample(pop[[h]], ns[h], replace = TRUE))
    for (r in seq_len(npair)) {
      w <- welch(smp[[pairs[r, 1]]], smp[[pairs[r, 2]]])
      if (!is.finite(w["t"])) next
      c1 <- qt(0.975, w["df"]); c2 <- qt(0.95, w["df"])
      up025[b, r] <- w["t"] > c1; lo025[b, r] <- w["t"] < -c1
      up05[b, r]  <- w["t"] > c2; lo05[b, r]  <- w["t"] < -c2
      if (up025[b, r] || lo025[b, r]) {          # GH critical value > qt(.975)
        cg <- qtukey(1 - alpha, k, w["df"]) / sqrt(2)
        gh_up[b, r] <- w["t"] > cg; gh_lo[b, r] <- w["t"] < -cg
      }
    }
  }
  list(up05 = colMeans(up05), lo05 = colMeans(lo05),
       up025 = colMeans(up025), lo025 = colMeans(lo025),
       two05 = colMeans(up025 | lo025),
       fwe = mean(rowSums(gh_up | gh_lo) > 0),
       any_up = mean(rowSums(gh_up) > 0), any_lo = mean(rowSums(gh_lo) > 0))
}

## ---------------------------------------------------------------------
## Run all designs
## ---------------------------------------------------------------------
ca05 <- c_alpha(0.05); ca025 <- c_alpha(0.025)
pair_rows <- list(); fam_rows <- list()
for (dn in names(designs)) {
  ns <- designs[[dn]]
  cat("\nRunning design", dn, "with n =", paste(ns, collapse = ", "), "...\n")
  gD <- gammaD(ns)
  s  <- run_design(ns)
  pair_rows[[dn]] <- data.frame(
    design = dn, pair = pair_names,
    n_i = ns[pairs[, 1]], n_j = ns[pairs[, 2]], gD = gD,
    pred_upper_.05 = 0.05 - ca05 * gD, sim_upper_.05 = s$up05,
    pred_lower_.05 = 0.05 + ca05 * gD, sim_lower_.05 = s$lo05,
    pred_upper_.025 = 0.025 - ca025 * gD, sim_upper_.025 = s$up025,
    pred_lower_.025 = 0.025 + ca025 * gD, sim_lower_.025 = s$lo025,
    sim_two_sided_.05 = s$two05, row.names = NULL)
  se_imb <- sqrt((s$any_up + s$any_lo - (s$any_up - s$any_lo)^2) / R_sim)
  fam_rows[[dn]] <- data.frame(
    design = dn, n = paste(ns, collapse = "/"), max_abs_gD = max(abs(gD)),
    max_one_sided_.05 = max(c(s$up05, s$lo05)),
    min_one_sided_.05 = min(c(s$up05, s$lo05)),
    two_sided_range = sprintf("%.4f-%.4f", min(s$two05), max(s$two05)),
    GH_familywise = s$fwe, GH_any_upper = s$any_up, GH_any_lower = s$any_lo,
    GH_imbalance = s$any_up - s$any_lo, se_imbalance = se_imb,
    se_fwe = sqrt(s$fwe * (1 - s$fwe) / R_sim), row.names = NULL)
}
pr <- do.call(rbind, pair_rows); fam <- do.call(rbind, fam_rows)

cat("\nPairwise results (one-sided at 0.05 per tail; predicted = first order)\n")
print(format(pr[, c("design", "pair", "n_i", "n_j", "gD", "pred_upper_.05",
                    "sim_upper_.05", "pred_lower_.05", "sim_lower_.05",
                    "sim_two_sided_.05")], digits = 3), row.names = FALSE)
cat("\nDesign summary (Games-Howell family at nominal", alpha, ")\n")
print(format(fam, digits = 3), row.names = FALSE)

err <- with(pr, abs(c(pred_upper_.05 - sim_upper_.05, pred_lower_.05 - sim_lower_.05)))
cat(sprintf("\nAgreement over all designs: median |pred - sim| = %.4f, max = %.4f, corr = %.3f\n",
            median(err), max(err),
            cor(c(pr$pred_upper_.05, pr$pred_lower_.05), c(pr$sim_upper_.05, pr$sim_lower_.05))))
cat(sprintf("If skewness were ignored: median |0.05 - sim| = %.4f\n",
            median(abs(c(pr$sim_upper_.05, pr$sim_lower_.05) - 0.05))))
gap <- pr$sim_lower_.05 - pr$sim_upper_.05
cat("Sign of (lower - upper) agrees with sign of gamma_D in",
    sum(sign(gap) == sign(pr$gD)), "of", nrow(pr), "pair-designs\n")

write.csv(alloc_tab, paste0("results/09_S3_", dataset, "_designs.csv"), row.names = FALSE)
write.csv(pr,  paste0("results/09_S3_", dataset, "_pairs.csv"), row.names = FALSE)
write.csv(fam, paste0("results/09_S3_", dataset, "_family.csv"), row.names = FALSE)

## ---------------------------------------------------------------------
## Figure S3.2: predicted vs resampled one-sided rates, by design
## (one journal column, 3.5 in wide; 400 dpi)
## ---------------------------------------------------------------------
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
png(paste0("figures/09_S3_", dataset, "_pred_vs_sim.png"),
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

## Figure S3.1: the population by group
png(paste0("figures/09_S3_", dataset, "_boxplot.png"),
    width = 5.5, height = 3.4, units = "in", res = 400, pointsize = 9)
par(mar = c(2.6, 3.8, 0.6, 0.6), mgp = c(2.5, 0.6, 0), las = 1, tcl = -0.3)
boxplot(y ~ g, ylab = paste0(ifelse(dataset == "Salaries", "Salary", "Price"),
                             " (", unit, ")"), xlab = "", col = "grey90",
        outcex = 0.4)
dev.off()

cat("\n"); print(sessionInfo()$R.version$version.string)
