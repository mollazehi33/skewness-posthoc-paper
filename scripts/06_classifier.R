# =============================================================
# scripts/06_classifier.R
# Study E: sensitivity and specificity of the "at risk" check that
# uses the estimated gamma_D, with the Bradley thresholds of Table 12
# (alpha = 0.05: stringent 0.0454, liberal 0.2269).
#
# Run:  source("scripts/06_classifier.R")
# Time: 270 settings x R = 2000; a few minutes.
# =============================================================

source("R/functions.R")
source("R/functions2.R")
source("R/classifier.R")

catalog <- list(
  normal = list(family = "normal",    par = NA),
  ln025  = list(family = "lognormal", par = 0.25),
  ln05   = list(family = "lognormal", par = 0.5),
  ln075  = list(family = "lognormal", par = 0.75),
  gamma4 = list(family = "gamma",     par = 4),
  gamma1 = list(family = "gamma",     par = 1),
  chisq3 = list(family = "chisq",     par = 3)
)

pairs <- data.frame(
  dist_i = c("ln025", "ln05", "ln075", "gamma4", "gamma1", "chisq3",
             "ln05", "gamma4", "normal"),
  dist_j = c("ln025", "ln05", "ln075", "gamma4", "gamma1", "chisq3",
             "gamma1", "ln075", "gamma1"),
  stringsAsFactors = FALSE
)
designs <- data.frame(n_i = c(10, 10, 10, 20, 20, 40),
                      n_j = c(10, 20, 40, 20, 40, 40))
ratios  <- c(0.25, 0.5, 1, 2, 4)

settings <- merge(merge(pairs, designs), data.frame(sd_ratio = ratios))

cls <- run_classifier_study(settings, catalog, R = 2000,
                            thresholds = c(stringent = 0.0454, liberal = 0.2269),
                            seed = 20261216, tag = "06_classifier")
