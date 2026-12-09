# =============================================================
# scripts/02d_gap_vs_n_gamma1.R
# Study C: tail gap on the robustness curve as the group sizes grow,
# gamma parent (shape 1, skewness 2).
# Designs (10, 40) and (10, 20) multiplied by 1, 2, 4, 8.
# Produces Figure 5 of the article.
#
# Run:  source("scripts/02d_gap_vs_n_gamma1.R")
# Time: roughly 15-30 minutes (B = 4e6, 8 cells, largest n = 320).
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/gap_study.R")

out_gamma1 <- run_gap_study(
  dist         = list(family = "gamma", par = 1),
  base_designs = list(c(10, 40), c(10, 20)),
  multipliers  = c(1, 2, 4, 8),
  B            = 4e6,
  seed         = 20261210,
  tag          = "02d_gap_vs_n_gamma1"
)
