# =============================================================
# scripts/05_gh_study.R
# Study D: Games-Howell with k = 3 and k = 4 skewed groups.
#   - How does the TWO-SIDED familywise error compare with its Gaussian
#     limit (Proposition 2.1; see scripts/07 and R/gaussian_limit.R)?
#   - Is the DIRECTIONAL familywise error unbalanced, even when every
#     pair is on its robustness curve ("curve" designs)?
# "balanced_identical" is a control: by symmetry its imbalance is 0.
# Each replicate is tested with estimated df (the procedure as used) and
# with fixed thresholds at the population df (what the theory covers).
#
# Run:  source("scripts/05_gh_study.R")
# Time: with B = 2e5, roughly 15-30 minutes. When the pattern is clear,
#       rerun the interesting designs with B = 1e6.
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/gh_sim.R")

g1   <- list(family = "gamma",     par = 1)
g4   <- list(family = "gamma",     par = 4)
ln05 <- list(family = "lognormal", par = 0.5)

designs <- list(
  # k = 3
  list(name = "k3_balanced_identical", ns = c(20, 20, 20), sds = c(1, 1, 1),
       dists = list(g1, g1, g1)),
  list(name = "k3_equal_n_hetero",     ns = c(20, 20, 20), sds = c(1, 2, 4),
       dists = list(g1, g1, g1)),
  list(name = "k3_curve",              ns = c(10, 20, 40), sds = "curve",
       dists = list(g1, g1, g1)),
  list(name = "k3_negative_pairing",   ns = c(10, 20, 40), sds = c(4, 2, 1),
       dists = list(g1, g1, g1)),
  list(name = "k3_mixed_curve",        ns = c(10, 20, 40), sds = "curve",
       dists = list(ln05, g1, g4)),
  # k = 4
  list(name = "k4_curve",              ns = c(10, 20, 30, 40), sds = "curve",
       dists = list(g1, g1, g1, g1)),
  list(name = "k4_equal_n_hetero",     ns = c(20, 20, 20, 20), sds = c(1, 1.5, 2, 3),
       dists = list(g1, g1, g1, g1))
)

gh <- run_gh_study(designs, multipliers = c(1, 2, 4), B = 2e5,
                   alphas = c(0.01, 0.05), seed = 20261215, tag = "05_gh_study")
