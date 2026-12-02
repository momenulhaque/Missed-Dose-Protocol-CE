# Missed-dose protocols for methadone in British Columbia: target trial emulation

Analysis code for:

> Mondol MH, Min JE, Zanette M, Hossain MB, Kurz M, Bach P, et al. *Comparative effectiveness of missed dose management for methadone in British Columbia, Canada: population-based target trial emulation.* (Manuscript under review.)

Study protocol:

> Mondol MH, Min JE, Kurz M, Zanette M, Hossain MB, Bach P, et al. Comparative effectiveness of missed dose protocols of opioid agonist treatment in British Columbia, Canada: protocol for a population-based target trial emulation. *BMJ Open.* 2025;15(7):e098318. doi:[10.1136/bmjopen-2024-098318](https://doi.org/10.1136/bmjopen-2024-098318)

Changes from the protocol are listed in eTable 8 of Supplement 1.

## Study overview

We emulated two target trials of methadone reinitiation after a first interruption of **3-4 days** or **5-14 days** that occurred within 30 days of treatment initiation (BC, 01/01/2010 to 31/12/2022). The trials compared four reinitiation strategies:

| Code level | Strategy |
|---|---|
| `no reversion` | No dose change (reference) |
| `1-<50%` | <50% dose reduction |
| `>=50%/<=40mg` | ≥50% dose reduction or ≤40 mg |
| `increase` | Dose increase |

The outcomes were overdose-related acute care visits (reported at 1 month) and treatment discontinuation (reported at 12 months).

The analysis has the following steps:

1. **Propensity scores.** We fitted a multinomial logistic regression (`nnet::multinom`). Stabilized weights were truncated at the 99th percentile.
2. **Outcome model.** We fitted a weighted pooled logistic regression on 14-day person-intervals. It included treatment, a natural cubic spline of the interval (3 df), and covariates whose SMD stayed ≥0.1 after weighting (year, last daily dose, number of prior episodes).
3. **Standardization.** For every episode, the model predicts the hazard for every interval up to the horizon under each strategy. Survival is accumulated within each episode and then averaged over episodes (`predict_cuminc_fixed()`). "1 month" is read at day 28 and "12 months" at day 364.
4. **Inference.** Point estimates come from the fitted coefficients. The 95% compatibility intervals come from 499 draws from the multivariate normal distribution of the coefficients, using a cluster-robust variance clustered on individual.

## Repository structure

| File | Purpose |
|---|---|
| `00_functions.R` | Packages and shared functions: `ps_model_wt()` (multinomial PS), `ps_model_lasso()` and `ps_model_xgb()` (hdPS), `expand_person_period()`, `predict_cuminc_fixed()` (standardized risks and CIs), `make_table1()`, hdPS covariate helpers |
| `01_main_analysis_met.R` | Primary analysis: cohorts, PS weights, Table 2 / eTable 2, love plots (eFigure 2), max SMD table, standardized risks |
| `02_sa_analysis_1_met.R` | Sensitivity analyses that change the sample, timeline, exposure or outcome: >30 days, first episode, <80 / ≥80 mg, high-fentanyl area, ≥1 year of treatment, 30-day washout, 4-day trial, fentanyl era, 5-category exposure, composite overdose, all-cause acute care, ≥30-day discontinuation |
| `02_sa_analysis_2_met.R` | Sensitivity analyses that change the model or causal contrast: overlap weights, hdPS (LASSO), hdPS with xgboost, per-protocol analysis with IPCW (3-day intervals) |
| `02_sa_cluster_met.R` | Geographic cluster sensitivity analysis: LHAs pooled within HSDA, cluster added to the PS model, variation in strategies across clusters |
| `03_KM_curves_met.R` | Unadjusted Kaplan-Meier curves (eFigures 3-4) and unadjusted 1- and 12-month risks |
| `03_risk_curves_met.R` | Standardized cumulative incidence curves (Figures 2-3, curve panels) |
| `03_forestplot_main_met.R` | Risk and risk-difference forest plots (Figures 2-3) |
| `03_sa_tables_met.R` | eTables 4-7 (Excel and Word) |

## Data

The analysis uses linked population-based health administrative data from British Columbia:
- PharmaNet;
- Medical Services Plan;
- Discharge Abstract Database;
- National Ambulatory Care Reporting System;
- BC Vital Statistics;
- BC Corrections;
- Perinatal Services BC;
- Social Development and Poverty Reduction;
- the client roster.

**These data are not publicly available and are not included in this repository.** Access may be requested through the data stewards.

The scripts read analytic files prepared in SAS 9.4 (cohort construction is not part of this repository):

| File | Used by |
|---|---|
| `TT_analytic_prev_sens_nw_m.sas7bdat` | Primary analysis and most sensitivity analyses |
| `TT_analytic_incid_sens_nw_m.sas7bdat` | First-episode analysis |
| `TT_analytic_alls_m.sas7bdat` | Cumulative treatment time (≥1 year analysis) |
| `tt_analytic_rprev_sens_nw_m.sas7bdat` | All interruptions within episodes (per-protocol censoring) |
| `TT_analytic_prev_cl_sens_nw_m.sas7bdat` | Geographic cluster analysis (includes LHA/HSDA) |

The geographic cluster analysis also needs three public crosswalk files, read from `Results/`:
- `BC_LHA_HSDA_HA_crosswalk_JM.csv`;
- `BC_LHA_nearby_within_HSDA_JM.csv`;
- `BC_HSDA_nearby_within_HA_JM.csv`.

The commented block in `02_sa_cluster_met.R` rebuilds them from the 2018 BC health boundaries (`bcmaps`, `sf`).

## Requirements

R 4.5.1. Main packages:
- **Data and modelling:** `tidyverse`, `haven`, `nnet`, `splines`, `sandwich`, `mvtnorm`, `Matrix`, `survival`;
- **Balance and tables:** `cobalt`, `tableone`, `survey`;
- **hdPS:** `glmnet`, `xgboost`, `autoCovariateSelection`;
- **Figures:** `patchwork`, `cowplot`, `forestploter`;
- **Output files:** `writexl`, `openxlsx`, `officer`, `flextable`;
- **Rebuilding the crosswalk only:** `sf`, `bcmaps`.

`00_functions.R` loads a few more packages used by helper functions.

Note: `xgboost` exports its own `slice()`, so `dplyr::slice()` is written out in full where it is used.

## How to run

1. Set the paths at the top of each script:
   ```r
   source(".../00_functions.R")
   DATA_DIR <- "path/to/SAS/analytic/files/"
   RES_DIR  <- "path/to/Results/"
   ```
   The scripts create `PScore/`, `Risk/`, `Tables/` and `Figures/` under `RES_DIR`.
2. Run the scripts in this order:
   ```
   01_main_analysis_met.R      # must run first: saves the primary PS weights reused later
   02_sa_analysis_1_met.R
   02_sa_analysis_2_met.R
   02_sa_cluster_met.R
   03_KM_curves_met.R
   03_risk_curves_met.R
   03_forestplot_main_met.R
   03_sa_tables_met.R          # needs all 02_ outputs
   ```

Random draws use `set.seed(2026)`. The hdPS and per-protocol steps take the longest to run.

## Outputs and where they appear

| Output (`RES_DIR`) | Manuscript item |
|---|---|
| `Tables/Table2_tr2.csv`, `Table2_tr3.csv`, `Tables/Max_SMD_Before_After_Weighting.xlsx` | Table 2, eTable 2 |
| `Figures/smd_love_plots_tr2.jpg`, `smd_love_plots_tr3.jpg` | eFigure 2 |
| `Tables/main_results_1m_12m.csv` | Results text, Abstract |
| `Figures/Figure2_OD_RD.jpg`, `Figures/Adjusted_Risk_OD_Combined.jpg` | Figure 2 |
| `Figures/Figure3_DIS_RD.jpg`, `Figures/Adjusted_Risk_Discont_Combined.jpg` | Figure 3 |
| `Figures/Unadjusted_*_KM_*.jpg`, `Tables/Unadjusted_Risk_30_365_Days.csv` | eFigures 3-4, Results text |
| `Tables/sa_eTables_4_7.xlsx`, `.docx` | eTables 4-7 |
| `Tables/sa_geo_*.csv` | eMethods 3 |
| `PScore/*.rds`, `Risk/*.rds` | Intermediate objects |

Risk objects have the structure `list(od = list(curve, ci), dis = list(curve, ci))`. Each `ci` contains:
- `risks`: `trt`, `horizon`, `risk`, `risk_lower`, `risk_upper`;
- `contrasts`: RD and RR with 95% CIs, relative to no dose change;
- `sim_data`: the 499 draws.

## Data privacy

`PScore/*.rds` files contain individual-level records (IDs, dates, outcomes). Do not commit them, or any other file derived from the linked data, to this repository. Before sharing tables or figures, check them against the data stewards' small-cell suppression rules. Suggested `.gitignore` entries:

```
Results/PScore/
Results/Risk/
*.sas7bdat
*.rds
```

## Contact

Momenul Haque Mondol, School of Population and Public Health, University of British Columbia.

## Funding

This work was funded by the National Institutes of Health/National Institute on Drug Abuse (R01-DA050629) and Health Canada's Substance Use and Addictions Program.
