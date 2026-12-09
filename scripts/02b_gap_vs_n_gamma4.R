# =============================================================
# scripts/02b_gap_vs_n_gamma4.R
# Check 2b: repeat the gap-vs-n check with a distribution whose
# higher moments are small (gamma, shape 4, skewness 1), and with
# larger group sizes, to see whether the gap reaches the
# theoretical rate n^(-3/2).
#
# Run:  source("scripts/02b_gap_vs_n_gamma4.R")
# Time: roughly 10-25 minutes (B = 2e6, 12 cells, largest n = 320).
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/gap_study.R")

out_gamma4 <- run_gap_study(
  dist        = list(family = "gamma", par = 4),
  multipliers = c(1, 2, 4, 8),
  B           = 2e6,
  seed        = 20261208,
  tag         = "02b_gap_vs_n_gamma4"
)

# The lognormal (0.75) and gamma (1) runs are in scripts 02c and 02d.
