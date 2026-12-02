library(tidyverse)
library(haven)
library(nnet)
library(splines)
library(sandwich)
library(mvtnorm)
library(tableone)
library(survey)
library(cobalt)
library(patchwork)
library(cowplot)
library(writexl)

source("H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/00_functions.R")


# 0. SETTINGS ##################################################################
DATA_DIR <- "E:/SAS Data/Missed dose protocol_v2/"
RES_DIR  <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"
dir.create(paste0(RES_DIR, "PScore"),  recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Risk"),    recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Tables"),  recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Figures"), recursive = TRUE, showWarnings = FALSE)

TRT_LEVELS <- c("no reversion", "1-<50%", ">=50%/<=40mg", "increase")

# outcome variables kept in the PS data (the extra ones are used by the sensitivity analyses)
out_vars <- c("sens_discont", "time_discont",
              "sens_od_acute", "time_od_acute",
              "sens_all_acute", "time_all_acute",
              "sens_od_death", "time_od_death",
              "sens_discont30", "time_discont30")

clust_vars <- c("studyid_rev", "episode", "time0")

baselinevars <- c(
  "sexM", "age_lt30", "age_30_39", "age_40_49", "age_ge50",
  "rural", "year", "po_preOUD", "phy_att_gr2", "social_assist",
  "ret_length", "home_grp_b", "incar_grp_bl", "drug_acute", "cci_gt0",
  "copd_asthma", "sed_psy_med", "po", "sud", "aud", "smd", "hcv", "tob",
  "udt", "ddose_prev", "clin_size_b", "virtual_care", "pss"
)
continuous_vars <- c("ddose_prev", "year", "ret_length")

OUTCOME_COVS   <- c("year", "ddose_prev", "prior_episode")
HORIZONS_CURVE <- c(seq(14, 357, by = 14), 365)
HORIZONS_CI    <- sort(unique(c(HORIZONS_CURVE, 30, 60, 90, 180)))
N_SIM          <- 999

VAR_LABELS <- c(
  sexM          = "Sex: Male",
  age_lt30      = "Age category: 18-29",
  age_30_39     = "Age category: 30-39",
  age_40_49     = "Age category: 40-49",
  age_ge50      = "Age category: 50+",
  rural         = "Region: Rural",
  year          = "Year of reinitiation date",
  po_preOUD     = "Opioid dispensations other than treatment* before OUD indication",
  phy_att_gr2   = "Attachment to the prescriber who reinitiated",
  social_assist = "Receipt of income assistance in the past year",
  ret_length    = "Duration of treatment episode before time zero",
  home_grp_b    = "Unstable housing in past 5 years",
  incar_grp_bl  = "Incarcerated in the past year",
  drug_acute    = "Drug-related acute care visits in the past month",
  cci_gt0       = "Charlson Comorbidity Index (>0)",
  copd_asthma   = "Asthma or COPD (ever)",
  sed_psy_med   = "Dispensations of psychiatric or sedative medication (past month)",
  po            = "Opioid dispensations other than treatment* (past month)",
  sud           = "Other substance use disorder (ever)",
  aud           = "Alcohol use disorder (ever)",
  smd           = "Serious mental disorder (ever)",
  hcv           = "Hepatitis C (ever)",
  tob           = "Tobacco use disorder (past year)",
  udt           = "Urine drug test in the past month",
  ddose_prev    = "Last daily dose",
  clin_size_b   = "Large practice size (>300 clients)",
  virtual_care  = "Virtual care in past month",
  pss           = "Concurrent opioid and stimulant dispensations (past month)",
  prior_episode = "Number of prior treatment episodes"
)

TRT_PLOT_LABELS <- c("no reversion" = "No dose change",
                     "1-<50%"       = "<50% reduction",
                     ">=50%/<=40mg" = "≥50% reduction or ≤40mg",
                     "increase"     = "Dose increase")

clean_trt_all <- function(dat) {
  dat |>
    mutate(trt_s456 = if_else(trt_s456 %in% c("1-<25%", "25-<50%"), "1-<50%", trt_s456)) |>
    rename(trt = trt_s456) |>
    filter(trt %in% TRT_LEVELS) |>
    mutate(trt = factor(trt, levels = TRT_LEVELS),
           prior_episode = as.numeric(episode - 1))
}


# 1. DATA ######################################################################
# Primary analysis: reinitiation within 30 days of episode start (ret_length <= 30)
raw_all <- read_sas(file.path(DATA_DIR, "TT_analytic_prev_sens_nw_m.sas7bdat"))

dat_tr2_all <- raw_all |>
  filter(trial_gap %in% 3:4) |>
  clean_trt_all() |>
  filter(ret_length <= 30)

dat_tr3_all <- raw_all |>
  filter(trial_cat == "5-14") |>
  clean_trt_all() |>
  filter(ret_length <= 30)

rm(raw_all); gc()


# 2. PROPENSITY SCORE WEIGHTS (stabilized, truncated at the 99th percentile) ###
## MET 3-4 days #####
ps_tr2_all <- ps_model_wt(
  dat             = dat_tr2_all,
  exposure        = "trt",
  baselinevars    = c(baselinevars, "prior_episode"),
  continuous_vars = c(continuous_vars, "prior_episode"),
  out_vars        = out_vars,
  clust_vars      = clust_vars
)
saveRDS(ps_tr2_all, paste0(RES_DIR, "PScore/", "ps_weight_tr2_34d_all.rds"))

## MET 5-14 days #####
ps_tr3_all <- ps_model_wt(
  dat             = dat_tr3_all,
  exposure        = "trt",
  baselinevars    = c(baselinevars, "prior_episode"),
  continuous_vars = c(continuous_vars, "prior_episode"),
  out_vars        = out_vars,
  clust_vars      = clust_vars
)
saveRDS(ps_tr3_all, paste0(RES_DIR, "PScore/", "ps_weight_tr3_all.rds"))

summary(ps_tr2_all$data_weights$wt_trunc)
summary(ps_tr3_all$data_weights$wt_trunc)


# 3. TABLE 2: BASELINE CHARACTERISTICS AND SMDs ################################
tab2_tr2 <- make_table1(paste0(RES_DIR, "PScore/", "ps_weight_tr2_34d_all.rds"),
                        bvars = c(baselinevars, "prior_episode"),
                        cont_vars = c(continuous_vars, "prior_episode"))
tab2_tr3 <- make_table1(paste0(RES_DIR, "PScore/", "ps_weight_tr3_all.rds"),
                        bvars = c(baselinevars, "prior_episode"),
                        cont_vars = c(continuous_vars, "prior_episode"))

write.csv(tab2_tr2, paste0(RES_DIR, "Tables/", "Table2_tr2.csv"))
write.csv(tab2_tr3, paste0(RES_DIR, "Tables/", "Table2_tr3.csv"))


# 4. SMD LOVE PLOTS (eFigure 2) ################################################
fmla <- as.formula(paste("trt ~", paste(c(baselinevars, "prior_episode"), collapse = " + ")))
plot_var_labels <- VAR_LABELS[names(VAR_LABELS) %in% c(baselinevars, "prior_episode")]

prep_balance_data <- function(ps_fit) {
  ps_fit$data_weights |>
    mutate(trt = factor(recode(as.character(trt), !!!TRT_PLOT_LABELS), levels = unname(TRT_PLOT_LABELS)),
           incar_grp_bl  = ifelse(incar_grp_bl == "1_pastyear", 1, 0),
           prior_episode = as.numeric(as.character(prior_episode)))
}

love_panel <- function(dat, comparator, title, show_y = FALSE) {
  d <- dat |> filter(trt %in% c("No dose change", comparator)) |> mutate(trt = droplevels(trt))

  prep <- bal.tab(fmla, data = d, weights = d$wt_trunc, estimand = "ATE", m.threshold = 0.1,
                  s.d.denom = "pooled", un = TRUE, stats = "mean.diffs")

  love.plot(prep, stat = "mean.diffs", stars = "none", thresholds = c(m = 0.1), abs = FALSE,
            var.names = plot_var_labels, sample.names = c("Before weighting", "After weighting"),
            position = "none", line = FALSE, colors = c("black", "red"), shapes = c(17, 16), size = 3.5) +
    geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    scale_x_continuous(limits = c(-0.6, 0.6), breaks = c(-0.4, -0.2, 0, 0.2, 0.4), expand = c(0, 0)) +
    labs(x = "SMD", y = NULL, title = title) +
    theme(title = element_text(color = "black", size = 12),
          panel.grid = element_blank(),
          axis.line = element_line(color = "black"),
          axis.ticks.length = unit(0.2, "cm"),
          axis.ticks.y = element_line(linewidth = 0.8, color = "black"),
          axis.text.x = element_text(color = "black", size = 11),
          axis.text.y = if (show_y) element_text(color = "black", size = 10) else element_blank(),
          axis.title.x = element_text(size = 11),
          legend.title = element_blank(),
          legend.text = element_text(size = 11, color = "black"),
          legend.key = element_blank())
}

love_row <- function(ps_fit) {
  dat <- prep_balance_data(ps_fit)
  p_1 <- love_panel(dat, "<50% reduction",          "<50% reduction\nvs\nno change", show_y = TRUE)
  p_2 <- love_panel(dat, "≥50% reduction or ≤40mg", "≥50% reduction or ≤40mg\nvs\nno change")
  p_3 <- love_panel(dat, "Dose increase",           "Dose increase\nvs\nno change")

  row <- (p_1 + plot_spacer() + p_2 + plot_spacer() + p_3) +
    plot_layout(widths = c(1, 0.05, 1, 0.05, 1), guides = "collect") &
    guides(color = guide_legend(override.aes = list(size = 4)),
           shape = guide_legend(override.aes = list(size = 4))) &
    theme(legend.position = "bottom", legend.direction = "horizontal",
          legend.title = element_blank(), legend.text = element_text(size = 11, color = "black"),
          legend.key = element_blank())

  plot_spacer() + row + plot_layout(heights = c(0.03, 0.97))
}

jpeg(paste0(RES_DIR, "Figures/", "smd_love_plots_tr2.jpg"), width = 4200, height = 2400, res = 300)
print(love_row(ps_tr2_all))
dev.off()

jpeg(paste0(RES_DIR, "Figures/", "smd_love_plots_tr3.jpg"), width = 4200, height = 2400, res = 300)
print(love_row(ps_tr3_all))
dev.off()


# 5. MAXIMUM ABSOLUTE SMD BEFORE AND AFTER WEIGHTING ###########################
max_abs_sign <- function(x) x[which.max(abs(x))]

get_pairwise_smd <- function(dat, comparator) {
  d <- dat |> filter(trt %in% c("No dose change", comparator)) |> mutate(trt = droplevels(trt))
  prep <- bal.tab(fmla, data = d, weights = d$wt_trunc, estimand = "ATE",
                  s.d.denom = "pooled", un = TRUE, stats = "mean.diffs")
  bal <- as.data.frame(prep$Balance)
  tibble(variable = rownames(bal), smd_before = bal$Diff.Un, smd_after = bal$Diff.Adj)
}

max_smd <- function(ps_fit, trial_label) {
  dat <- prep_balance_data(ps_fit)
  map_dfr(TRT_PLOT_LABELS[-1], ~ get_pairwise_smd(dat, .x)) |>
    group_by(variable) |>
    summarise(max_abs_smd_before_weighting = round(max_abs_sign(smd_before), 4),
              max_abs_smd_after_weighting  = round(max_abs_sign(smd_after), 4), .groups = "drop") |>
    mutate(trial = trial_label,
           variable_label = coalesce(unname(VAR_LABELS[variable]), variable), .before = 1)
}

smd_max_tr2 <- max_smd(ps_tr2_all, "3-4 days")
smd_max_tr3 <- max_smd(ps_tr3_all, "5-14 days")

write_xlsx(list("All_Trials"    = bind_rows(smd_max_tr2, smd_max_tr3),
                "TR2_3-4_Days"  = smd_max_tr2,
                "TR3_5-14_Days" = smd_max_tr3),
           path = paste0(RES_DIR, "Tables/", "Max_SMD_Before_After_Weighting.xlsx"))


# 6. STANDARDIZED CUMULATIVE INCIDENCE #########################################
# curve: point estimates for the figures; ci: point estimates + 95% CIs (499 draws)
run_risk <- function(ps_fit, time_var, event_var, wt_type = "wt_trunc") {
  long_dat <- expand_person_period(ps_fit$data_weights, time_var = time_var,
                                   event_var = event_var, interval_length = 14)
  list(
    curve = predict_cuminc_fixed(Dat_expanded = long_dat, trt_var = "trt", covs = OUTCOME_COVS,
                                 horizons = HORIZONS_CURVE, cluster_var = "studyid_rev",
                                 conf_int = FALSE, ref_group = "no reversion", wt_type = wt_type),
    ci    = predict_cuminc_fixed(Dat_expanded = long_dat, trt_var = "trt", covs = OUTCOME_COVS,
                                 horizons = HORIZONS_CI, cluster_var = "studyid_rev", samples = N_SIM,
                                 conf_int = TRUE, ref_group = "no reversion", wt_type = wt_type)
  )
}

## MET 3-4 days #####
set.seed(2026)
risk_tr2 <- list(od  = run_risk(ps_tr2_all, "time_od_acute", "sens_od_acute"),
                 dis = run_risk(ps_tr2_all, "time_discont",  "sens_discont"))
saveRDS(risk_tr2, paste0(RES_DIR, "Risk/", "risk_tr2.rds"))

## MET 5-14 days #####
set.seed(2026)
risk_tr3 <- list(od  = run_risk(ps_tr3_all, "time_od_acute", "sens_od_acute"),
                 dis = run_risk(ps_tr3_all, "time_discont",  "sens_discont"))
saveRDS(risk_tr3, paste0(RES_DIR, "Risk/", "risk_tr3.rds"))


# 7. RESULTS AT 1 MONTH (OVERDOSE) AND 12 MONTHS (DISCONTINUATION) #############
ci_txt <- function(est, lo, hi) sprintf("%.2f (%.2f, %.2f)", 100 * est, 100 * lo, 100 * hi)

results_table <- function(risk, ps_fit, trial_label) {
  n_by_trt <- table(ps_fit$data_weights$trt)
  bind_rows(od  = risk$od$ci$risks  |> filter(horizon == 30),
            dis = risk$dis$ci$risks |> filter(horizon == 365), .id = "outcome") |>
    left_join(bind_rows(od  = risk$od$ci$contrasts  |> filter(horizon == 30),
                        dis = risk$dis$ci$contrasts |> filter(horizon == 365), .id = "outcome"),
              by = c("outcome", "trt", "horizon")) |>
    mutate(trial     = trial_label,
           strategy  = TRT_PLOT_LABELS[trt],
           episodes  = as.integer(n_by_trt[trt]),
           risk_95ci = ci_txt(risk, risk_lower, risk_upper),
           rd_95ci   = if_else(trt == "no reversion", "Reference", ci_txt(RD, RD_lower, RD_upper))) |>
    arrange(factor(outcome, levels = c("od", "dis")), match(trt, TRT_LEVELS)) |>
    select(outcome, trial, strategy, episodes, horizon, risk_95ci, rd_95ci)
}

main_results <- bind_rows(results_table(risk_tr2, ps_tr2_all, "3-4 days"),
                          results_table(risk_tr3, ps_tr3_all, "5-14 days"))
print(main_results, n = Inf)
write_csv(main_results, paste0(RES_DIR, "Tables/", "main_results_1m_12m.csv"))
