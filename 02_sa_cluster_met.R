# =============================================================================
# STEPS
#   0. Settings
#   1. Geographic files (LHA-HSDA-HA crosswalk + nearby-area lists)
#   2. Load data and attach geography
#   3. Build clusters (pool LHAs within HSDA, then HSDAs within HA)
#   4. Variation in dose adjustment across clusters
#   5. Propensity score weights with cluster fixed effect
#   6. Covariate balance (max SMD)
#   7. Cumulative incidence (risk curves and CIs)
#   8. Results table at 1 and 12 months
# =============================================================================



# 0. SETTINGS ##################################################################

library(tidyverse)
library(haven)
library(nnet)
library(splines)
library(sandwich)
library(mvtnorm)
library(cobalt)
library(data.table)

source("H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/00_functions.R")

DATA_DIR <- "E:/SAS Data/Missed dose protocol_v3/"
RES_DIR  <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"
dir.create(paste0(RES_DIR, "PScore"), recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Risk"),   recursive = TRUE, showWarnings = FALSE)
dir.create(paste0(RES_DIR, "Tables"), recursive = TRUE, showWarnings = FALSE)

TRT_LEVELS <- c("no reversion", "1-<50%", ">=50%/<=40mg", "increase")
TRT_LABELS <- c("no reversion" = "No dose change",
                "1-<50%"       = "<50% reduction",
                ">=50%/<=40mg" = "≥50% reduction or ≤40mg",
                "increase"     = "Dose increase")

out_vars   <- c("sens_discont", "time_discont",
                "sens_od_acute", "time_od_acute")

clust_vars <- c("studyid_rev", "episode", "time0")

baselinevars <- c(
  "sexM", "age_lt30", "age_30_39", "age_40_49", "age_ge50",
  "rural", "year", "po_preOUD", "phy_att_gr2", "social_assist",
  "ret_length", "home_grp_b", "incar_grp_bl", "drug_acute", "cci_gt0",
  "copd_asthma", "sed_psy_med", "po", "sud", "aud", "smd", "hcv", "tob",
  "udt", "ddose_prev", "clin_size_b", "virtual_care", "pss"
)
continuous_vars <- c("ddose_prev", "year", "ret_length")

OUTCOME_COVS <- c("year", "ddose_prev", "prior_episode")

HORIZONS_CURVE <- c(seq(14, 357, by = 14), 365)
HORIZONS_CI    <- sort(unique(c(HORIZONS_CURVE, 30, 60, 90, 180)))
N_SIM          <- 499

MIN_PER_STRATEGY <- 1

clean_trt_all <- function(dat) {
  dat |>
    mutate(
      trt_s456 = if_else(trt_s456 %in% c("1-<25%", "25-<50%"), "1-<50%", trt_s456)
    ) |>
    rename(trt = trt_s456) |>
    filter(trt %in% TRT_LEVELS) |>
    mutate(trt = factor(trt, levels = TRT_LEVELS),
           prior_episode = as.numeric(episode - 1))
}



# 1. GEOGRAPHIC FILES ##########################################################
# library(sf)
# library(bcmaps)
# 
# code <- function(x, width) str_pad(str_remove_all(as.character(x), "[^0-9]"), width, pad = "0")
# 
# lha_sf <- health_lha(ask = FALSE) |> st_make_valid() |> st_transform(3005) |>
#   transmute(lha_id = code(LOCAL_HLTH_AREA_CODE, 3), lha_name = LOCAL_HLTH_AREA_NAME,
#             hsda_id = code(HLTH_SERVICE_DLVR_AREA_CODE, 2), ha_id = code(HLTH_AUTHORITY_CODE, 1)) |>
#   group_by(lha_id, lha_name, hsda_id, ha_id) |> summarise(do_union = TRUE, .groups = "drop")
# 
# hsda_sf <- health_hsda(ask = FALSE) |> st_make_valid() |> st_transform(3005) |>
#   transmute(hsda_id = code(HLTH_SERVICE_DLVR_AREA_CODE, 2), hsda_name = HLTH_SERVICE_DLVR_AREA_NAME,
#             ha_id = code(HLTH_AUTHORITY_CODE, 1)) |>
#   group_by(hsda_id, hsda_name, ha_id) |> summarise(do_union = TRUE, .groups = "drop")
# 
# # nearby units within the same parent area (LHA within HSDA, HSDA within HA)
# nearby <- function(x, id, parent, max_n) {
#   id_vec     <- x[[id]]
#   parent_vec <- x[[parent]]
#   dist_km    <- units::drop_units(st_distance(x)) / 1000
#   touching   <- st_touches(x)
#   map_dfr(seq_len(nrow(x)), function(i) {
#     cand <- which(parent_vec == parent_vec[i] & seq_len(nrow(x)) != i)
#     if (length(cand) == 0) return(NULL)
#     tibble(id = id_vec[i], parent_id = parent_vec[i], neighbor = id_vec[cand],
#            shares_boundary = cand %in% touching[[i]],
#            distance_km = as.numeric(dist_km[i, cand])) |>
#       arrange(desc(shares_boundary), distance_km) |>
#       mutate(nearby_rank = row_number()) |>
#       slice_head(n = max_n)
#   })
# }
# 
# write_csv(st_drop_geometry(lha_sf),  paste0(DATA_DIR, "BC_LHA_HSDA_HA_crosswalk_JM.csv"))
# write_csv(st_drop_geometry(hsda_sf), paste0(DATA_DIR, "BC_HSDA_HA_crosswalk_JM.csv"))
# nearby(lha_sf, "lha_id", "hsda_id", 10) |>
#   transmute(lha_id = id, hsda_id = parent_id, nearby_rank, neighbor_lha_id = neighbor,
#             shares_boundary, boundary_distance_km = distance_km) |>
#   write_csv(paste0(DATA_DIR, "BC_LHA_nearby_within_HSDA_JM.csv"))
# nearby(hsda_sf, "hsda_id", "ha_id", 4) |>
#   transmute(hsda_id = id, ha_id = parent_id, nearby_rank, neighbor_hsda_id = neighbor,
#             shares_boundary, boundary_distance_km = distance_km) |>
#   write_csv(paste0(DATA_DIR, "BC_HSDA_nearby_within_HA_JM.csv"))

lha_xwalk <- read_csv(paste0(RES_DIR, "BC_LHA_HSDA_HA_crosswalk_JM.csv"),
                      col_types = cols(lha_id = "i", hsda_id = "i", ha_id = "i", .default = "c"))

lha_nb <- read_csv(paste0(RES_DIR, "BC_LHA_nearby_within_HSDA_JM.csv"), show_col_types = FALSE) |>
  transmute(id = as.integer(lha_id), neighbor = as.integer(neighbor_lha_id),
            shares_boundary, distance_km = boundary_distance_km, nearby_rank)

hsda_nb <- read_csv(paste0(RES_DIR, "BC_HSDA_nearby_within_HA_JM.csv"), show_col_types = FALSE) |>
  transmute(id = as.integer(hsda_id), neighbor = as.integer(neighbor_hsda_id),
            shares_boundary, distance_km = boundary_distance_km, nearby_rank)



# 2. LOAD DATA AND ATTACH GEOGRAPHY ############################################

raw_all <- read_sas(file.path(DATA_DIR, "TT_analytic_prev_cl_sens_nw_m.sas7bdat"))
# HSDA and HA from the LHA crosswalk; drop unknown LHA or LHA-HSDA conflicts
add_geography <- function(dat) {
  dat |>
    mutate(
      lha_id        = as.integer(clnt_lha),
      hsda_id       = lha_xwalk$hsda_id[match(lha_id, lha_xwalk$lha_id)],
      ha_id         = lha_xwalk$ha_id[match(lha_id, lha_xwalk$lha_id)],
      hsda_recorded = as.integer(clnt_hsda),
      geo_ok        = !is.na(hsda_id) &
                      (hsda_recorded %in% c(99, NA) | hsda_recorded == hsda_id)
    )
}

dat_tr2_all <- raw_all |>
  filter(trial_gap %in% 3:4) |>
  clean_trt_all() |>
  filter(ret_length <= 30) |>
  add_geography()

dat_tr3_all <- raw_all |>
  filter(trial_cat == "5-14") |>
  clean_trt_all() |>
  filter(ret_length <= 30) |>
  add_geography()

rm(raw_all); gc()

count(dat_tr2_all, geo_ok)
count(dat_tr3_all, geo_ok)

# complete cases before clustering, so ps_model_wt() drops no rows later
ps_vars <- c(baselinevars, "prior_episode")

dat_tr2_all <- dat_tr2_all |> filter(geo_ok) |> drop_na(all_of(ps_vars))
dat_tr3_all <- dat_tr3_all |> filter(geo_ok) |> drop_na(all_of(ps_vars))



# 3. BUILD CLUSTERS ############################################################
# Merge the least-supported group with the nearby group giving the best support
# until every group has all four strategies

strategy_counts <- function(dat, unit) {
  tab <- table(factor(dat[[unit]]), dat$trt)
  matrix(tab, nrow = nrow(tab), dimnames = dimnames(tab))
}

pool_units <- function(counts, nb, level, parent) {
  groups  <- setNames(as.list(rownames(counts)), paste0(level, "_", rownames(counts)))
  support <- function(units) colSums(counts[units, , drop = FALSE])
  step    <- 0
  log     <- NULL

  repeat {
    s   <- lapply(groups, support)
    bad <- names(groups)[sapply(s, function(x) any(x < MIN_PER_STRATEGY))]
    if (length(bad) == 0 || length(groups) == 1) break

    cur <- bad[order(sapply(s[bad], function(x) sum(x > 0)), sapply(s[bad], min),
                     sapply(s[bad], sum), bad)][1]

    cand <- map_dfr(setdiff(names(groups), cur), function(g) {
      link <- nb[(nb$id %in% groups[[cur]] & nb$neighbor %in% groups[[g]]) |
                   (nb$id %in% groups[[g]]  & nb$neighbor %in% groups[[cur]]), ]
      if (nrow(link) == 0) return(NULL)
      merged <- support(c(groups[[cur]], groups[[g]]))
      tibble(group = g, all_present = all(merged >= MIN_PER_STRATEGY),
             min_n = min(merged), n_present = sum(merged > 0),
             added = sum(support(groups[[g]])), boundary = any(link$shares_boundary),
             distance = min(link$distance_km), rank = min(link$nearby_rank))
    })
    if (nrow(cand) == 0) break

    best <- cand |>
      arrange(desc(all_present), desc(min_n), desc(n_present), added,
              desc(boundary), distance, rank, group) |>
      dplyr::slice(1)

    step   <- step + 1
    new_id <- sprintf("%s_%s_POOL_%02d", level, parent, step)
    log    <- bind_rows(log, tibble(parent = parent, merged = paste(cur, "+", best$group),
                                    new_group = new_id, distance_km = best$distance))
    groups[[new_id]] <- c(groups[[cur]], groups[[best$group]])
    groups[c(cur, best$group)] <- NULL
    groups <- groups[order(names(groups))]
  }

  list(map = tibble(unit = as.integer(unlist(groups)),
                    group = rep(names(groups), lengths(groups)),
                    n_units = rep(lengths(groups), lengths(groups))),
       log = log)
}

make_clusters <- function(dat) {
  lha_res <- map(split(dat, dat$hsda_id), ~ pool_units(strategy_counts(.x, "lha_id"), lha_nb,
                                                        "LHA", .x$hsda_id[1]))
  hsda_res <- map(split(dat, dat$ha_id), ~ pool_units(strategy_counts(.x, "hsda_id"), hsda_nb,
                                                       "HSDA", .x$ha_id[1]))

  lha_map  <- map_dfr(lha_res,  "map") |> select(lha_id = unit, lha_group = group)
  hsda_map <- map_dfr(hsda_res, "map") |> select(hsda_id = unit, hsda_group = group, n_hsda = n_units)

  dat <- dat |> left_join(lha_map, by = "lha_id") |> left_join(hsda_map, by = "hsda_id")

  # LHA groups still lacking a strategy fall back to the whole HSDA
  lha_ok <- dat |> count(lha_group, trt, .drop = FALSE) |>
    group_by(lha_group) |> summarise(lha_ok = all(n >= MIN_PER_STRATEGY))

  dat |>
    left_join(lha_ok, by = "lha_group") |>
    mutate(
      cluster = factor(case_when(n_hsda > 1 ~ hsda_group,
                                 !lha_ok    ~ paste0("HSDA_", hsda_id),
                                 TRUE       ~ lha_group)),
      cluster_type = case_when(n_hsda > 1 ~ "HSDAs pooled within HA",
                               !lha_ok    ~ "Whole HSDA",
                               str_detect(lha_group, "POOL") ~ "LHAs pooled within HSDA",
                               TRUE ~ "Single LHA")
    ) |>
    structure(merge_log = bind_rows(map_dfr(lha_res, "log"), map_dfr(hsda_res, "log")))
}

dat_tr2_all <- make_clusters(dat_tr2_all)
dat_tr3_all <- make_clusters(dat_tr3_all)


write_csv(attr(dat_tr2_all, "merge_log"), paste0(RES_DIR, "Tables/", "sa_geo_merge_log_tr2.csv"))
write_csv(attr(dat_tr3_all, "merge_log"), paste0(RES_DIR, "Tables/", "sa_geo_merge_log_tr3.csv"))

# both should return 0 rows
count(dat_tr2_all, cluster, trt, .drop = FALSE) |> filter(n < MIN_PER_STRATEGY)
count(dat_tr3_all, cluster, trt, .drop = FALSE) |> filter(n < MIN_PER_STRATEGY)

cluster_summary <- function(dat, trial_label) {
  size <- count(dat, cluster)$n
  tibble(trial = trial_label, episodes = nrow(dat), LHAs = n_distinct(dat$lha_id),
         clusters    = n_distinct(dat$cluster),
         single_LHA  = n_distinct(dat$cluster[dat$cluster_type == "Single LHA"]),
         pooled_LHAs = n_distinct(dat$cluster[dat$cluster_type == "LHAs pooled within HSDA"]),
         pooled_HSDAs_or_whole_HSDA = n_distinct(dat$cluster[dat$cluster_type %in%
                                                   c("HSDAs pooled within HA", "Whole HSDA")]),
         size_median = median(size), size_min = min(size), size_max = max(size))
}

clusters_all <- bind_rows(cluster_summary(dat_tr2_all, "3-4 days"),
                          cluster_summary(dat_tr3_all, "5-14 days"))
print(clusters_all, width = Inf)
write_csv(clusters_all, paste0(RES_DIR, "Tables/", "sa_geo_cluster_summary.csv"))



# 4. VARIATION IN DOSE ADJUSTMENT ACROSS CLUSTERS ##############################

strategy_variation <- function(dat, trial_label) {

  mix <- count(dat, cluster, trt, .drop = FALSE) |>
    group_by(cluster) |>
    mutate(cluster_n = sum(n), pct = 100 * n / cluster_n) |>
    ungroup()

  tab <- table(droplevels(dat$cluster), dat$trt)
  ct  <- chisq.test(tab, simulate.p.value = TRUE, B = 2000)

  mix |>
    group_by(trt) |>
    summarise(overall_pct = 100 * sum(n) / sum(cluster_n),
              median_pct = median(pct),
              q1_pct = quantile(pct, 0.25), q3_pct = quantile(pct, 0.75),
              min_pct = min(pct), max_pct = max(pct), .groups = "drop") |>
    mutate(trial = trial_label, strategy = TRT_LABELS[as.character(trt)],
           chisq_p = ct$p.value,
           cramers_v = sqrt(ct$statistic / (sum(tab) * (min(dim(tab)) - 1))),
           .before = 1)
}

variation_all <- bind_rows(strategy_variation(dat_tr2_all, "3-4 days"),
                           strategy_variation(dat_tr3_all, "5-14 days"))
print(variation_all, width = Inf)
write_csv(variation_all, paste0(RES_DIR, "Tables/", "sa_geo_strategy_variation.csv"))



# 5. PROPENSITY SCORE WEIGHTS WITH CLUSTER FIXED EFFECT ########################

## MET 3-4 days #####
ps_tr2_geo <- ps_model_wt(
  dat             = dat_tr2_all,
  exposure        = "trt",
  baselinevars    = c(baselinevars, "prior_episode", "cluster"),
  continuous_vars = c(continuous_vars, "prior_episode"),
  out_vars        = out_vars,
  clust_vars      = clust_vars,
  maxit           = 1000
)
ps_tr2_geo$model$convergence   # 0 = converged
saveRDS(ps_tr2_geo, paste0(RES_DIR, "PScore/", "sa_ps_tr2_geo.rds"))

## MET 5-14 days #####
ps_tr3_geo <- ps_model_wt(
  dat             = dat_tr3_all,
  exposure        = "trt",
  baselinevars    = c(baselinevars, "prior_episode", "cluster"),
  continuous_vars = c(continuous_vars, "prior_episode"),
  out_vars        = out_vars,
  clust_vars      = clust_vars,
  maxit           = 1000
)
ps_tr3_geo$model$convergence   # 0 = converged
saveRDS(ps_tr3_geo, paste0(RES_DIR, "PScore/", "sa_ps_tr3_geo.rds"))

summary(ps_tr2_geo$data_weights$wt_trunc)
summary(ps_tr3_geo$data_weights$wt_trunc)



# 6. COVARIATE BALANCE (MAX SMD) ###############################################

var_order <- c(baselinevars, "prior_episode")
fmla      <- as.formula(paste("trt ~", paste(var_order, collapse = " + ")))

max_abs_sign <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  x[which.max(abs(x))]
}

get_pairwise_smd <- function(dat, trt_levels) {
  d_sub <- dat |> filter(trt %in% trt_levels) |> mutate(trt = droplevels(factor(trt)))
  prep  <- bal.tab(fmla, data = d_sub, weights = d_sub$wt_trunc, estimand = "ATE",
                   s.d.denom = "pooled", un = TRUE, stats = "mean.diffs")
  bal <- as.data.frame(prep$Balance)
  tibble(variable = rownames(bal), smd_before = bal$Diff.Un, smd_after = bal$Diff.Adj)
}

max_smd <- function(ps_fit, trial_label) {
  dat <- ps_fit$data_weights |>
    mutate(incar_grp_bl  = ifelse(incar_grp_bl == "1_pastyear", 1, 0),
           prior_episode = as.numeric(as.character(prior_episode)))
  map_dfr(TRT_LEVELS[-1], ~ get_pairwise_smd(dat, c(TRT_LEVELS[1], .x))) |>
    group_by(variable) |>
    summarise(max_abs_smd_before = max_abs_sign(smd_before),
              max_abs_smd_after  = max_abs_sign(smd_after), .groups = "drop") |>
    mutate(trial = trial_label, .before = 1)
}

smd_geo <- bind_rows(max_smd(ps_tr2_geo, "3-4 days"),
                     max_smd(ps_tr3_geo, "5-14 days"))
smd_geo |> group_by(trial) |> summarise(max_after = max(abs(max_abs_smd_after)))
write_csv(smd_geo, paste0(RES_DIR, "Tables/", "sa_geo_max_SMD.csv"))



# 7. CUMULATIVE INCIDENCE ######################################################

risk <- list(tr2 = list(od = list(), dis = list()),
             tr3 = list(od = list(), dis = list()))

run_risk <- function(ps_fit, time_var, event_var) {
  long_dat <- expand_person_period(ps_fit$data_weights, time_var = time_var,
                                   event_var = event_var, interval_length = 14)
  list(
    curve = predict_cuminc_fixed(
      Dat_expanded = long_dat, trt_var = "trt", covs = OUTCOME_COVS,
      horizons = HORIZONS_CURVE, cluster_var = "studyid_rev",
      conf_int = FALSE, ref_group = "no reversion", wt_type = "wt_trunc"),
    ci = predict_cuminc_fixed(
      Dat_expanded = long_dat, trt_var = "trt", covs = OUTCOME_COVS,
      horizons = HORIZONS_CI, cluster_var = "studyid_rev", samples = N_SIM,
      conf_int = TRUE, ref_group = "no reversion", wt_type = "wt_trunc")
  )
}

## MET 3-4 days #####
set.seed(2026)
risk$tr2$od  <- run_risk(ps_tr2_geo, "time_od_acute", "sens_od_acute")
risk$tr2$dis <- run_risk(ps_tr2_geo, "time_discont",  "sens_discont")
saveRDS(risk$tr2, paste0(RES_DIR, "Risk/", "sa_risk_tr2_geo.rds"))

## MET 5-14 days #####
set.seed(2026)
risk$tr3$od  <- run_risk(ps_tr3_geo, "time_od_acute", "sens_od_acute")
risk$tr3$dis <- run_risk(ps_tr3_geo, "time_discont",  "sens_discont")
saveRDS(risk$tr3, paste0(RES_DIR, "Risk/", "sa_risk_tr3_geo.rds"))



# 8. RESULTS TABLE AT 1 AND 12 MONTHS ##########################################

ci_txt <- function(est, lo, hi) sprintf("%.2f (%.2f, %.2f)", 100 * est, 100 * lo, 100 * hi)

results_table <- function(res, trial_label, n_by_trt) {
  bind_rows(od = res$od$ci$risks |> filter(horizon == 30),
            dis = res$dis$ci$risks |> filter(horizon == 365), .id = "outcome") |>
    left_join(bind_rows(od = res$od$ci$contrasts |> filter(horizon == 30),
                        dis = res$dis$ci$contrasts |> filter(horizon == 365), .id = "outcome"),
              by = c("outcome", "trt", "horizon")) |>
    mutate(trial = trial_label,
           strategy = TRT_LABELS[as.character(trt)],
           episodes = as.integer(n_by_trt[as.character(trt)]),
           risk_95ci = ci_txt(risk, risk_lower, risk_upper),
           rd_95ci   = if_else(trt == TRT_LEVELS[1], "Reference", ci_txt(RD, RD_lower, RD_upper))) |>
    arrange(factor(outcome, levels = c("od", "dis")), match(trt, TRT_LEVELS)) |>
    select(outcome, trial, strategy, episodes, horizon, risk_95ci, rd_95ci)
}

geo_results <- bind_rows(
  results_table(risk$tr2, "3-4 days",  table(ps_tr2_geo$data_weights$trt)),
  results_table(risk$tr3, "5-14 days", table(ps_tr3_geo$data_weights$trt))
)
print(geo_results, n = Inf)
write_csv(geo_results, paste0(RES_DIR, "Tables/", "sa_geo_results.csv"))
