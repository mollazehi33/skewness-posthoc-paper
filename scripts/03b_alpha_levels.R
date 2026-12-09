# =============================================================
# scripts/03b_alpha_levels.R
# Studies A and B repeated at alpha = 0.01, 0.025 and 0.05, with
#   - the first-order prediction (our Theorem 1)
#   - the second-order prediction of Xu, Cui & Gupta (2009)
#   - Xu's corrected statistic h(Tw) as a competitor method.
# Off-curve grid of sd ratios plus the on-curve point for each design.
#
# Run:  source("scripts/03b_alpha_levels.R")
# Time: 7 parents x 3 designs x 6 sd ratios = 126 cells, B = 1e5 each;
#       roughly 10-20 minutes.
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/functions3.R")

set.seed(20261214)
B       <- 1e5
alphas  <- c(0.01, 0.025, 0.05)
designs <- list(c(10, 40), c(10, 20), c(20, 20))
ratios  <- c(0.25, 0.5, 1, 2, 4)            # sd_i / sd_j, off the curve

parents <- list(
  list(family = "lognormal", par = 0.25),
  list(family = "lognormal", par = 0.5),
  list(family = "lognormal", par = 0.75),
  list(family = "gamma",     par = 4),
  list(family = "gamma",     par = 1),
  list(family = "chisq",     par = 3),
  list(family = "normal",    par = NA)       # control: no skewness
)

cells <- list()
for (dist in parents) for (d in designs) {
  g  <- dist_skew(dist)
  on <- if (g != 0) curve_sd_ratio_general(d[1], d[2], g, g) else NA
  for (r in c(ratios, on)) {
    if (is.na(r)) next
    cat(sprintf("%s %s, n = (%d, %d), sd ratio %.3f\n",
                dist$family, format(dist$par), d[1], d[2], r))
    cell <- sim_cell_multi(d[1], d[2], sd_i = r, sd_j = 1, dist_i = dist,
                           B = B, alphas = alphas)
    cell$on_curve <- isTRUE(all.equal(r, on))
    cells[[length(cells) + 1]] <- cell
  }
}
res <- do.call(rbind, cells)
write.csv(res, "results/03b_alpha_levels.csv", row.names = FALSE)
cat("\nSaved results/03b_alpha_levels.csv\n")
cat("Next: source('scripts/04_prediction_accuracy.R') to summarise it.\n")
