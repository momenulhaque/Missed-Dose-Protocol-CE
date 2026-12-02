# Sensitivity analyses (eTables 4-7):
#   5. Causal contrast (per-protocol: censoring at the next interruption of >=3 days)
#   6. Model specification (overlap weights, hdPS, hdPS with machine learning)

library(tidyverse)
library(haven)
library(nnet)
library(splines)
library(sandwich)
library(mvtnorm)
library(glmnet)
library(xgboost)
library(autoCovariateSelection)

source("H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/00_functions.R")


# 0. SETTINGS ##################################################################
DATA_DIR <- "E:/SAS Data/Missed dose protocol_v2/"
RES_DIR  <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"
dir.create(paste0(RES_DIR, "PScore"), recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Risk"),   recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Tables"), recursive = TRUE, showWarnings = FALSE)

TRT_LEVELS <- c("no reversion", "1-<50%", ">=50%/<=40mg", "increase")

out_vars <- c("sens_discont", "time_discont",
              "sens_od_acute", "time_od_acute",
              "sens_all_acute", "time_all_acute")

clust_vars <- c("studyid_rev", "episode", "time0")

baselinevars <- c(
  "sexM", "age_lt30", "age_30_39", "age_40_49", "age_ge50",
  "rural", "year", "po_preOUD", "phy_att_gr2", "social_assist",
  "ret_length", "home_grp_b", "incar_grp_bl", "drug_acute", "cci_gt0",
  "copd_asthma", "sed_psy_med", "po", "sud", "aud", "smd", "hcv", "tob",
  "udt", "ddose_prev", "clin_size_b", "virtual_care", "pss", "prior_episode"
)
continuous_vars <- c("ddose_prev", "year", "ret_length", "prior_episode")

# columns created by the PS functions (not covariates)
wt_cols <- c("ps", "stab_numerator", "wt_stab", "wt_trunc", "ps_trunc", "ow_wt", "ow_wt_trunc")

OUTCOME_COVS   <- c("year", "ddose_prev", "prior_episode")
HORIZONS_CURVE <- c(seq(14, 357, by = 14), 365)
HORIZONS_CI    <- sort(unique(c(HORIZONS_CURVE, 30, 60, 90, 180)))
N_SIM          <- 499

run_risk <- function(dat_weights, time_var, event_var, wt_type = "wt_trunc") {
  long_dat <- expand_person_period(dat_weights, time_var = time_var,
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

ps_tr2_all <- readRDS(paste0(RES_DIR, "PScore/", "ps_weight_tr2_34d_all.rds"))
ps_tr3_all <- readRDS(paste0(RES_DIR, "PScore/", "ps_weight_tr3_all.rds"))


# 1. OVERLAP WEIGHTS (primary PS model) ########################################
set.seed(2026)
risk <- list(od  = run_risk(ps_tr2_all$data_weights, "time_od_acute", "sens_od_acute", wt_type = "ow_wt"),
             dis = run_risk(ps_tr2_all$data_weights, "time_discont",  "sens_discont",  wt_type = "ow_wt"))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr2_ow.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_tr3_all$data_weights, "time_od_acute", "sens_od_acute", wt_type = "ow_wt"),
             dis = run_risk(ps_tr3_all$data_weights, "time_discont",  "sens_discont",  wt_type = "ow_wt"))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr3_ow.rds"))


# 2. hdPS (LASSO multinomial PS with up to 200 empirical covariates) ###########
clean_trt_hdPS <- function(dat) {
  dat |>
    mutate(trt_s456 = if_else(trt_s456 %in% c("1-<25%", "25-<50%"), "1-<50%", trt_s456)) |>
    rename(trt = trt_s456) |>
    filter(trt %in% TRT_LEVELS) |>
    mutate(trt = factor(trt, levels = TRT_LEVELS),
           prior_episode = as.numeric(episode - 1),
           unique_id = paste0(studyid_rev, "_", time0))
}

raw_all <- read_sas(file.path(DATA_DIR, "TT_analytic_prev_sens_nw_m.sas7bdat"))
dat_tr2_all <- raw_all |> filter(trial_gap %in% 3:4) |> clean_trt_hdPS() |> filter(ret_length <= 30)
dat_tr3_all <- raw_all |> filter(trial_cat == "5-14") |> clean_trt_hdPS() |> filter(ret_length <= 30)
rm(raw_all); gc()

fit_hdps <- function(dat) {
  dat_emp <- get_dat_all_prev_m(dat1 = dat)
  vars.empirical <- setdiff(names(dat_emp), names(dat))

  dat_emp <- dat_emp |>
    mutate(time_od_acute = ifelse(time_od_acute <= 0, 1e-5, time_od_acute),
           time_discont  = ifelse(time_discont  <= 0, 1e-5, time_discont))

  vars.empirical_le200 <- select_top200_empirical_covariates(dat.all = dat_emp,
                                                             time_var = "time_discont",
                                                             event_var = "sens_discont",
                                                             max_vars = 200, nfolds = 5,
                                                             vars.empirical = vars.empirical)

  ps_model_lasso(dat = dat_emp, exposure = "trt", trunc_low = 0, trunc_high = 0.99,
                 out_vars = out_vars, clust_vars = clust_vars,
                 baselinevars = c(baselinevars, vars.empirical_le200),
                 continuous_vars = c("age_st", continuous_vars))
}

set.seed(2026)
ps_tr2_hdps <- fit_hdps(dat_tr2_all)
saveRDS(ps_tr2_hdps, paste0(RES_DIR, "PScore/", "sa_ps_tr2_hdPS.rds"))

set.seed(2026)
ps_tr3_hdps <- fit_hdps(dat_tr3_all)
saveRDS(ps_tr3_hdps, paste0(RES_DIR, "PScore/", "sa_ps_tr3_hdPS.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_tr2_hdps$data_weights, "time_od_acute", "sens_od_acute"),
             dis = run_risk(ps_tr2_hdps$data_weights, "time_discont",  "sens_discont"))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr2_hdPS.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_tr3_hdps$data_weights, "time_od_acute", "sens_od_acute"),
             dis = run_risk(ps_tr3_hdps$data_weights, "time_discont",  "sens_discont"))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr3_hdPS.rds"))


# 3. hdPS WITH MACHINE LEARNING (xgboost PS, same covariates as hdPS) ##########
fit_hdps_ml <- function(ps_hdps) {
  dat <- ps_hdps$data_weights
  vars.emp <- setdiff(names(dat), c(out_vars, clust_vars, baselinevars, "trt", wt_cols))
  ps_model_xgb(dat = dat, exposure = "trt", trunc_low = 0, trunc_high = 0.99,
               out_vars = out_vars, clust_vars = clust_vars,
               baselinevars = baselinevars, continuous_vars = c("age_st", continuous_vars),
               emp_vars = vars.emp)
}

set.seed(2026)
ps_tr2_ml <- fit_hdps_ml(ps_tr2_hdps)
saveRDS(ps_tr2_ml, paste0(RES_DIR, "PScore/", "sa_ps_tr2_hdPS_ML.rds"))

set.seed(2026)
ps_tr3_ml <- fit_hdps_ml(ps_tr3_hdps)
saveRDS(ps_tr3_ml, paste0(RES_DIR, "PScore/", "sa_ps_tr3_hdPS_ML.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_tr2_ml$data_weights, "time_od_acute", "sens_od_acute"),
             dis = run_risk(ps_tr2_ml$data_weights, "time_discont",  "sens_discont"))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr2_hdPS_ML.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_tr3_ml$data_weights, "time_od_acute", "sens_od_acute"),
             dis = run_risk(ps_tr3_ml$data_weights, "time_discont",  "sens_discont"))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr3_hdPS_ML.rds"))

rm(dat_tr2_all, dat_tr3_all, ps_tr2_hdps, ps_tr3_hdps, ps_tr2_ml, ps_tr3_ml); gc()


# 4. PER-PROTOCOL: censor overdose follow-up at day 3 of the next interruption ##
# Baseline weights = primary PS weights (same sample and covariates).
# Time-varying weights = stabilized PS weight x stabilized IPCW, truncated at the 99th percentile; 3-day intervals.
PP_INTERVAL <- 3
HORIZONS_PP <- seq(3, 30, by = 3)

## all interruptions of >=3 days within each episode #####
interruption_registry <- read_sas(file.path(DATA_DIR, "tt_analytic_rprev_sens_nw_m.sas7bdat")) |>
  mutate(time0 = as.Date(time0)) |>
  filter(trial_gap >= 3) |>
  transmute(studyid_rev, episode,
            interruption_start_date = time0 - as.integer(trial_gap),
            interruption_day3_date  = interruption_start_date + 2L) |>
  distinct()

apply_day3_censoring <- function(dat, max_followup = 365) {
  next_interruption <- dat |>
    select(studyid_rev, episode, time0) |>
    left_join(interruption_registry, by = c("studyid_rev", "episode"), relationship = "many-to-many") |>
    filter(interruption_start_date > time0, interruption_day3_date <= time0 + max_followup) |>
    group_by(studyid_rev, episode, time0) |>
    slice_min(interruption_start_date, n = 1, with_ties = FALSE) |>
    ungroup()

  dat |>
    left_join(next_interruption, by = c("studyid_rev", "episode", "time0")) |>
    mutate(time_to_od_censor = as.numeric(interruption_day3_date - time0),
           time_to_od_censor = pmin(replace_na(time_to_od_censor, max_followup), max_followup),
           time_od_acute_pp  = pmin(time_od_acute, time_to_od_censor, max_followup, na.rm = TRUE),
           sens_od_acute_pp  = as.integer(sens_od_acute == 1 & time_od_acute <= time_to_od_censor &
                                            time_od_acute <= max_followup),
           is_censored_od    = as.integer(!is.na(interruption_day3_date) & time_to_od_censor < time_od_acute &
                                            time_to_od_censor < max_followup))
}

add_censor_event <- function(long_dat) {
  long_dat |>
    mutate(pp_id = interaction(studyid_rev, episode, time0, drop = TRUE)) |>
    arrange(pp_id, interval) |>
    group_by(pp_id) |>
    mutate(censor_event = as.integer(is_censored_od == 1 & row_number() == n())) |>
    ungroup()
}

add_od_ipcw <- function(long_dat, covariates, ps_weight = "wt_stab", trunc_high = 0.99) {
  den_model <- glm(reformulate(c("trt", "ns(interval, df = 3)", covariates), response = "censor_event"),
                   data = long_dat, family = binomial())
  num_model <- glm(reformulate(c("trt", "ns(interval, df = 3)"), response = "censor_event"),
                   data = long_dat, family = binomial())

  out <- long_dat |>
    mutate(p_cens_den = pmin(pmax(predict(den_model, type = "response"), 1e-6), 1 - 1e-6),
           p_cens_num = pmin(pmax(predict(num_model, type = "response"), 1e-6), 1 - 1e-6)) |>
    arrange(pp_id, interval) |>
    group_by(pp_id) |>
    mutate(prob_uncens_den = lag(cumprod(1 - p_cens_den), default = 1),
           prob_uncens_num = lag(cumprod(1 - p_cens_num), default = 1),
           stab_ipcw_od    = prob_uncens_num / pmax(prob_uncens_den, 0.01),
           wt_pp_od_raw    = .data[[ps_weight]] * stab_ipcw_od) |>
    ungroup()

  out |> mutate(wt_pp_od = pmin(wt_pp_od_raw, quantile(wt_pp_od_raw, trunc_high)))
}

run_pp <- function(ps_fit) {
  dat_pp <- apply_day3_censoring(ps_fit$data_weights |> mutate(time0 = as.Date(time0)))

  long_dat <- expand_person_period(dat_pp, time_var = "time_od_acute_pp",
                                   event_var = "sens_od_acute_pp", interval_length = PP_INTERVAL) |>
    add_censor_event() |>
    add_od_ipcw(covariates = baselinevars)

  print(summary(long_dat$wt_pp_od))
  print(dat_pp |> summarise(episodes = n(), censored = sum(is_censored_od),
                            pct_censored = 100 * mean(is_censored_od),
                            events_30d_itt = sum(sens_od_acute == 1 & time_od_acute <= 30, na.rm = TRUE),
                            events_30d_pp  = sum(sens_od_acute_pp == 1 & time_od_acute_pp <= 30, na.rm = TRUE)))

  list(od = list(
    ci = predict_cuminc_fixed(Dat_expanded = long_dat, trt_var = "trt", covs = OUTCOME_COVS,
                              horizons = HORIZONS_PP, cluster_var = "studyid_rev", samples = N_SIM,
                              conf_int = TRUE, ref_group = "no reversion", wt_type = "wt_pp_od",
                              interval_length = PP_INTERVAL)
  ))
}

set.seed(2026)
risk_tr2_pp <- run_pp(ps_tr2_all)
saveRDS(risk_tr2_pp, paste0(RES_DIR, "Risk/", "sa_risk_tr2_pp_od.rds"))

set.seed(2026)
risk_tr3_pp <- run_pp(ps_tr3_all)
saveRDS(risk_tr3_pp, paste0(RES_DIR, "Risk/", "sa_risk_tr3_pp_od.rds"))

risk_tr2_pp$od$ci$risks |> filter(horizon == 30)
risk_tr2_pp$od$ci$contrasts |> filter(horizon == 30)
risk_tr3_pp$od$ci$risks |> filter(horizon == 30)
risk_tr3_pp$od$ci$contrasts |> filter(horizon == 30)
