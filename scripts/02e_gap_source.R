# =============================================================
# scripts/02e_gap_source.R
# Check 2e: where does the n^(-1) gap on the curve come from?
# Same simulated T, three critical values (normal z, t with true df,
# t with estimated df). Gamma shape 1 (skewness 2).
#
# Run:  source("scripts/02e_gap_source.R")
# Time: roughly 6-10 minutes (B = 4e6, 8 cells).
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/crit_study.R")

out_src <- run_crit_study(
  dist        = list(family = "gamma", par = 1),
  multipliers = c(1, 2, 4, 8),
  B           = 4e6,
  seed        = 20261211,
  tag         = "02e_gap_source_gamma1"
)
