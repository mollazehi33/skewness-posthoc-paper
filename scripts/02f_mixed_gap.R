# =============================================================
# scripts/02f_mixed_gap.R
# Study C for MIXED shapes: does the residual
# on the robustness curve shrink as the groups grow?
# Also records alpha = 0.01, 0.025, 0.05 and Xu's corrected statistic.
#
# Run:  source("scripts/02f_mixed_gap.R")
# Time: long. 8 cells with B = 2e6 and groups up to n = 320;
#       on a typical laptop roughly 20-40 minutes.
#       For a quick trial first, set B <- 2e5 below.
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/functions3.R")
source("R/gap_study2.R")

B <- 2e6

# Gamma (shape 4) in group i, lognormal (0.75) in group j
# (the setting with the -0.0131 residual in Study B)
mix <- run_gap_study2(
  dist_i = list(family = "gamma",     par = 4),
  dist_j = list(family = "lognormal", par = 0.75),
  base_designs = list(c(10, 40), c(10, 20)),
  multipliers  = c(1, 2, 4, 8),
  B = B, seed = 20261213, tag = "02f_mixed_gamma4_ln075"
)
