# =============================================================
# scripts/02c_gap_vs_n_lognormal075.R
# Study C: tail gap on the robustness curve as the group sizes grow,
# lognormal parent (sigma = 0.75, skewness 3.26).
# Designs (10, 40), (10, 20), (20, 20) multiplied by 1, 2, 4, 8.
# Produces Figure 6 of the article.
#
# Run:  source("scripts/02c_gap_vs_n_lognormal075.R")
# Time: roughly 10-25 minutes (B = 2e6, 12 cells, largest n = 320).
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/gap_study.R")

out_ln075 <- run_gap_study(
  dist        = list(family = "lognormal", par = 0.75),
  multipliers = c(1, 2, 4, 8),
  B           = 2e6,
  seed        = 20261209,
  tag         = "02c_gap_vs_n_lognormal075"
)
