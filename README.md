# Skewness in Pairwise Welch Comparisons

R code for the article

> Mollazehi, M., & Abdel-Salam, A.-S. G. *Skewness in pairwise Welch comparisons: Valid Edgeworth expansions, a robustness curve and directional error in the Games–Howell procedure.*

The code reproduces every simulation, table and figure of the article and of Supplementary Material S3. It uses base R only; the S3 example also needs the `carData` package.

## Requirements

- R 4.6.2 or later (the results were produced with R 4.6.2)
- `carData`, for script 09 only: `install.packages("carData")`

## How to run

Open `skewness-posthoc-paper1.Rproj` in RStudio, or start R in this folder, and run any script with, for example,

```r
source("scripts/01_check_curve.R")
```

Each script sets its own random seed, writes its numbers to `results/` and its figures to `figures/`. The scripts are independent, except that script 04 reads the output of script 03b and script 07 reads the output of script 05. Run times on a typical laptop are given at the top of each script; the longest take 20 to 40 minutes.

## Contents

### `R/`: functions

| File | Contents |
|---|---|
| `functions.R` | Welch statistic, pairwise skewness coefficient, first-order prediction (Theorem 1), robustness curve, basic simulation cell |
| `functions2.R` | Further parent distributions, different shapes in the two groups, robustness curve for mixed shapes, memory-safe simulation |
| `functions3.R` | Kurtosis of each parent, second-order expansion and corrected statistic of Xu, Cui and Gupta (2009), simulation at several α levels |
| `gap_study.R`, `gap_study2.R` | Study C: residual error on the robustness curve as the group sizes grow (same shapes, mixed shapes) |
| `crit_study.R` | Study C: the same statistic with three critical values |
| `gh_sim.R` | Study D: Games–Howell and many-to-one comparisons with k groups, each replicate tested with estimated df and with fixed thresholds at the population df |
| `gaussian_limit.R` | Gaussian limit of the Games–Howell familywise error, the benchmark of Proposition 2.1 |
| `dir_predict.R` | First-order predicted directional imbalance (Appendix C, Propositions 2.2 and 2.3) |
| `classifier.R` | Study E: performance of the estimated pairwise skewness coefficient |

### `scripts/`: one script per study

| Script | Study | In the article |
|---|---|---|
| `01_check_curve.R` | A: first-order prediction off the curve | Figure 1, Study A table |
| `03_other_distributions.R` | B: other distributions and mixed shapes | Figures 2 and 3, Study B table |
| `03b_alpha_levels.R` | B, extended: three significance levels, second order, Xu's statistic | Table of rates by α level |
| `04_prediction_accuracy.R` | Accuracy of first- and second-order predictions (reads 03b) | Figure 4 |
| `02_gap_vs_n.R` | C: lognormal (0.5) | Study C table |
| `02b_gap_vs_n_gamma4.R` | C: gamma (4) | Study C table |
| `02c_gap_vs_n_lognormal075.R` | C: lognormal (0.75) | Figure 6, Study C table |
| `02d_gap_vs_n_gamma1.R` | C: gamma (1) | Figure 5, Study C table |
| `02e_gap_source.R` | C: source of the residual gap (three critical values) | Figure 7 |
| `02f_mixed_gap.R` | C: mixed shapes, gamma (4) / lognormal (0.75) | Figure 8 |
| `05_gh_study.R` | D: Games–Howell and many-to-one families | Figure 9, Study D table |
| `07_studyD_predictions.R` | D: predicted vs simulated directional imbalance, fixed and estimated thresholds, and the Gaussian limit of the familywise error (reads 05) | Figure 10, Tables 10 and 11 |
| `06_classifier.R` | E: estimating the pairwise skewness coefficient | Study E table |
| `08_airquality_example.R` | Real data: ozone by month (`datasets::airquality`) | Figures 11 and 12, Tables 14 and 15 |
| `09_supplement_S3_design_example.R` | Real population under five designs (`carData::Salaries`) | Supplementary Material S3 |
| `09b_redraw_S3_figure.R` | Redraws Figure S3.2 from the saved results of script 09 | Figure S3.2 |

### `results/` and `figures/`

The output of the scripts as used in the article. Rerunning a script overwrites its files.

## Version 1.1 (changes from 1.0)

- Study D (`R/gh_sim.R`, scripts 05 and 07): each replicate is now tested both with estimated degrees of freedom and with fixed thresholds at the population degrees of freedom; exact replicate-level standard errors of the directional imbalance.
- New `R/gaussian_limit.R`: Gaussian limit of the Games–Howell familywise error, used as the benchmark in Study D and Supplementary Material S3.
- Supplementary Material S3 (script 09): the heuristic allocations keep the total at exactly 60 observations (minimum 5: 5, 6 and 49); the heuristic uses |γ| because the skewnesses differ in sign. New script `09b` redraws Figure S3.2.

## Note on Study C

Scripts `02c` and `02d` contain the calls that produced `results/02c_*` and `results/02d_*` (Figures 5 and 6), with the settings recorded in those files. Their seeds follow the sequence used by the other scripts; a rerun reproduces the published values to within Monte Carlo error.

## Licence

The code is released under the MIT Licence (see `LICENSE`). Please cite the article if you use it (see `CITATION.cff`).
