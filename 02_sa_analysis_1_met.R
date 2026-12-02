# Sensitivity analyses (eTables 4-7):
#   1. Sample restriction, 2. Timeline restriction, 3. Exposure classification, 4. Outcome definition
# Each restriction refits the PS model in the restricted sample; outcome model and settings are the
# same as the primary analysis.

library(tidyverse)
library(haven)
library(nnet)
library(splines)
library(sandwich)
library(mvtnorm)

source("H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/00_functions.R")


# 0. SETTINGS ##################################################################
DATA_DIR <- "E:/SAS Data/Missed dose protocol_v2/"
RES_DIR  <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"
dir.create(paste0(RES_DIR, "PScore"), recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Risk"),   recursive = TRUE, showWarnings = FALSE)

TRT_LEVELS   <- c("no reversion", "1-<50%", ">=50%/<=40mg", "increase")
TRT_LEVELS_5 <- c("no reversion", "1-<50%", ">=50%/<=40mg", "increase <50%", "increase >=50%")

out_vars <- c("sens_discont", "time_discont",
              "sens_od_acute", "time_od_acute",
              "sens_all_acute", "time_all_acute")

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
N_SIM          <- 499

clean_trt_all <- function(dat) {
  dat |>
    mutate(trt_s456 = if_else(trt_s456 %in% c("1-<25%", "25-<50%"), "1-<50%", trt_s456)) |>
    rename(trt = trt_s456) |>
    filter(trt %in% TRT_LEVELS) |>
    mutate(trt = factor(trt, levels = TRT_LEVELS),
           prior_episode = as.numeric(episode - 1))
}

# risk curve + 95% CI for one outcome
run_risk <- function(dat_weights, time_var, event_var, covs = OUTCOME_COVS, wt_type = "wt_trunc") {
  long_dat <- expand_person_period(dat_weights, time_var = time_var,
                                   event_var = event_var, interval_length = 14)
  list(
    curve = predict_cuminc_fixed(Dat_expanded = long_dat, trt_var = "trt", covs = covs,
                                 horizons = HORIZONS_CURVE, cluster_var = "studyid_rev",
                                 conf_int = FALSE, ref_group = "no reversion", wt_type = wt_type),
    ci    = predict_cuminc_fixed(Dat_expanded = long_dat, trt_var = "trt", covs = covs,
                                 horizons = HORIZONS_CI, cluster_var = "studyid_rev", samples = N_SIM,
                                 conf_int = TRUE, ref_group = "no reversion", wt_type = wt_type)
  )
}

# refit PS in a restricted sample, then overdose and discontinuation risks
run_sa <- function(dat, trial, sa_name) {
  ps_fit <- ps_model_wt(
    dat             = dat,
    exposure        = "trt",
    baselinevars    = c(baselinevars, "prior_episode"),
    continuous_vars = c(continuous_vars, "prior_episode"),
    out_vars        = out_vars,
    clust_vars      = clust_vars
  )
  saveRDS(ps_fit, paste0(RES_DIR, "PScore/", "sa_ps_", trial, "_", sa_name, ".rds"))

  set.seed(2026)
  risk <- list(od  = run_risk(ps_fit$data_weights, "time_od_acute", "sens_od_acute"),
               dis = run_risk(ps_fit$data_weights, "time_discont",  "sens_discont"))
  saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_", trial, "_", sa_name, ".rds"))
}


# 1. DATA ######################################################################
## cumulative treatment time before time zero (>365 days = 1 year or longer) #####
dat_cum_oat <- read_sas(file.path(DATA_DIR, "TT_analytic_alls_m.sas7bdat")) |>
  arrange(studyid_rev, episode, myepisode, time0) |>
  group_by(studyid_rev, episode) |>
  mutate(
    gap_start      = if_else(myepisode == 1, replace_na(gap_betwn_epi, 0), 0),
    cum_gap_days   = first(cumsum(gap_start)),
    time_on_OAT    = as.numeric(time0 - f_oat_dt),
    cumulative_OAT = time_on_OAT - cum_gap_days,
    eli_cum_oat    = if_else(cumulative_OAT > 365, 1, 0)
  ) |>
  ungroup() |>
  select(studyid_rev, episode, time0, eli_cum_oat)

## analytic data (ret_length not restricted yet: the >30 days analysis uses it) #####
raw_all <- read_sas(file.path(DATA_DIR, "TT_analytic_prev_sens_nw_m.sas7bdat"))

dat_all <- raw_all |>
  left_join(dat_cum_oat, by = c("studyid_rev", "episode", "time0")) |>
  clean_trt_all() |>
  mutate(
    high_ddose         = if_else(ddose_prev >= 80, 1, 0),
    post_fentanyl      = if_else(time0 >= as.Date("2012-04-01"), 1, 0),
    high_fentanyl_area = if_else(clnt_lha >= 200 & clnt_lha < 400 & time0 >= as.Date("2016-04-01"), 1, 0)
  )

dat_tr2 <- dat_all |> filter(trial_gap %in% 3:4)
dat_tr3 <- dat_all |> filter(trial_cat == "5-14")

rm(dat_cum_oat, dat_all); gc()


# 2. SAMPLE RESTRICTION ########################################################
## first interruption more than 30 days after episode initiation #####
run_sa(dat_tr2 |> filter(ret_length > 30), "tr2", "GT30D")
run_sa(dat_tr3 |> filter(ret_length > 30), "tr3", "GT30D")

## interruptions at <80 mg #####
run_sa(dat_tr2 |> filter(ret_length <= 30, high_ddose == 0), "tr2", "dose_lt80")
run_sa(dat_tr3 |> filter(ret_length <= 30, high_ddose == 0), "tr3", "dose_lt80")

## interruptions at >=80 mg #####
run_sa(dat_tr2 |> filter(ret_length <= 30, high_ddose == 1), "tr2", "dose_ge80")
run_sa(dat_tr3 |> filter(ret_length <= 30, high_ddose == 1), "tr3", "dose_ge80")

## high fentanyl area #####
run_sa(dat_tr2 |> filter(ret_length <= 30, high_fentanyl_area == 1), "tr2", "high_fent_area")
run_sa(dat_tr3 |> filter(ret_length <= 30, high_fentanyl_area == 1), "tr3", "high_fent_area")

## >=1 year of cumulative treatment before episode initiation #####
run_sa(dat_tr2 |> filter(ret_length <= 30, eli_cum_oat == 1), "tr2", "cum_oat_1yr")
run_sa(dat_tr3 |> filter(ret_length <= 30, eli_cum_oat == 1), "tr3", "cum_oat_1yr")

## no treatment dispensing in the 30 days before episode initiation #####
run_sa(dat_tr2 |> filter(ret_length <= 30, gap30_eli == 1), "tr2", "washout30")
run_sa(dat_tr3 |> filter(ret_length <= 30, gap30_eli == 1), "tr3", "washout30")

## alternative trial: interruption of 4 days (3-4 day trial only) #####
run_sa(dat_tr2 |> filter(ret_length <= 30, trial_gap == 4), "tr2", "int4d")


# 3. TIMELINE RESTRICTION: fentanyl era (>= 04/01/2012) ########################
run_sa(dat_tr2 |> filter(ret_length <= 30, post_fentanyl == 1), "tr2", "post_fent")
run_sa(dat_tr3 |> filter(ret_length <= 30, post_fentanyl == 1), "tr3", "post_fent")


# 4. SAMPLE RESTRICTION: first interruption in the first treatment episode #####
# incident users file; prior_episode is 0 for everyone so it is not in the PS model.
# Outcome covariates: covariates with residual imbalance after weighting.
clean_trt <- function(dat) {
  dat |>
    mutate(trt_s456 = if_else(trt_s456 %in% c("1-<25%", "25-<50%"), "1-<50%", trt_s456)) |>
    rename(trt = trt_s456) |>
    filter(trt %in% TRT_LEVELS) |>
    mutate(trt = factor(trt, levels = TRT_LEVELS))
}

raw_first <- read_sas(file.path(DATA_DIR, "TT_analytic_incid_sens_nw_m.sas7bdat"))

dat_tr2_first <- raw_first |> filter(trial_gap %in% 3:4) |> clean_trt() |> filter(ret_length <= 30)
dat_tr3_first <- raw_first |> filter(trial_cat == "5-14") |> clean_trt() |> filter(ret_length <= 30)
rm(raw_first); gc()

covs_first_tr2 <- c("sed_psy_med", "aud", "sud", "po", "copd_asthma", "social_assist", "phy_att_gr2", "ddose_prev")
covs_first_tr3 <- c("year", covs_first_tr2)

## MET 3-4 days #####
ps_fit <- ps_model_wt(dat = dat_tr2_first, exposure = "trt",
                      baselinevars = baselinevars, continuous_vars = continuous_vars,
                      out_vars = out_vars, clust_vars = clust_vars)
saveRDS(ps_fit, paste0(RES_DIR, "PScore/", "sa_ps_tr2_first.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_fit$data_weights, "time_od_acute", "sens_od_acute", covs = covs_first_tr2),
             dis = run_risk(ps_fit$data_weights, "time_discont",  "sens_discont",  covs = covs_first_tr2))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr2_first.rds"))

## MET 5-14 days #####
ps_fit <- ps_model_wt(dat = dat_tr3_first, exposure = "trt",
                      baselinevars = baselinevars, continuous_vars = continuous_vars,
                      out_vars = out_vars, clust_vars = clust_vars)
saveRDS(ps_fit, paste0(RES_DIR, "PScore/", "sa_ps_tr3_first.rds"))

set.seed(2026)
risk <- list(od  = run_risk(ps_fit$data_weights, "time_od_acute", "sens_od_acute", covs = covs_first_tr3),
             dis = run_risk(ps_fit$data_weights, "time_discont",  "sens_discont",  covs = covs_first_tr3))
saveRDS(risk, paste0(RES_DIR, "Risk/", "sa_risk_tr3_first.rds"))


# 5. EXPOSURE CLASSIFICATION: 5 categories (dose increase split at 50%) ########
clean_trt_5cat <- function(dat) {
  dat |>
    mutate(
      trt = case_when(
        ddose_rev == 0                                                         ~ "no reversion",
        ddose_rev > 0 & ddose_rev < 50                                         ~ "1-<50%",
        (!is.na(ddose) & ddose < ddose_prev & ddose <= 40) | ddose_rev >= 50   ~ ">=50%/<=40mg",
        ddose_rev < 0 & ddose_rev > -50                                        ~ "increase <50%",
        ddose_rev <= -50                                                       ~ "increase >=50%"
      ),
      trt = droplevels(factor(trt, levels = TRT_LEVELS_5)),
      prior_episode = as.numeric(episode - 1)
    ) |>
    filter(!is.na(trt))
}

dat_tr2_5cat <- raw_all |> filter(trial_gap %in% 3:4) |> clean_trt_5cat() |> filter(ret_length <= 30)
dat_tr3_5cat <- raw_all |> filter(trial_cat == "5-14") |> clean_trt_5cat() |> filter(ret_length <= 30)

run_sa(dat_tr2_5cat, "tr2", "cat5")
run_sa(dat_tr3_5cat, "tr3", "cat5")

rm(raw_all, dat_tr2_5cat, dat_tr3_5cat); gc()


# 6. OUTCOME DEFINITION (primary PS weights, same sample) #######################
ps_tr2_all <- readRDS(paste0(RES_DIR, "PScore/", "ps_weight_tr2_34d_all.rds"))
ps_tr3_all <- readRDS(paste0(RES_DIR, "PScore/", "ps_weight_tr3_all.rds"))

add_comp_od <- function(dat) {
  dat |> mutate(time_od_comp = pmin(time_od_acute, time_od_death, na.rm = TRUE),
                sens_od_comp = pmax(sens_od_acute, sens_od_death, na.rm = TRUE))
}

## overdose-related acute care visits or overdose death #####
set.seed(2026)
saveRDS(list(od = run_risk(add_comp_od(ps_tr2_all$data_weights), "time_od_comp", "sens_od_comp")),
        paste0(RES_DIR, "Risk/", "sa_risk_tr2_comp_od.rds"))
set.seed(2026)
saveRDS(list(od = run_risk(add_comp_od(ps_tr3_all$data_weights), "time_od_comp", "sens_od_comp")),
        paste0(RES_DIR, "Risk/", "sa_risk_tr3_comp_od.rds"))

## all-cause acute care visits #####
set.seed(2026)
saveRDS(list(od = run_risk(ps_tr2_all$data_weights, "time_all_acute", "sens_all_acute")),
        paste0(RES_DIR, "Risk/", "sa_risk_tr2_all_acute.rds"))
set.seed(2026)
saveRDS(list(od = run_risk(ps_tr3_all$data_weights, "time_all_acute", "sens_all_acute")),
        paste0(RES_DIR, "Risk/", "sa_risk_tr3_all_acute.rds"))

## discontinuation: no treatment dispensing for 30 consecutive days #####
set.seed(2026)
saveRDS(list(dis = run_risk(ps_tr2_all$data_weights, "time_discont30", "sens_discont30")),
        paste0(RES_DIR, "Risk/", "sa_risk_tr2_discont30.rds"))
set.seed(2026)
saveRDS(list(dis = run_risk(ps_tr3_all$data_weights, "time_discont30", "sens_discont30")),
        paste0(RES_DIR, "Risk/", "sa_risk_tr3_discont30.rds"))
