# eTables 4-7: sensitivity analyses
#   eTable 4/5: 1-month overdose risk, 3-4 days / 5-14 days
#   eTable 6/7: 12-month discontinuation risk, 3-4 days / 5-14 days
# Estimates are suppressed when any strategy has fewer events during follow-up than MIN_EVENTS
# (same rule as the R2 tables: events over the whole follow-up used by the outcome model).

library(tidyverse)
library(openxlsx)
library(officer)
library(flextable)

RES_DIR <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"
OUT_DIR <- paste0(RES_DIR, "Tables/")

TRT_LABELS <- c("no reversion"   = "No change",
                "1-<50%"         = "<50% reduction",
                ">=50%/<=40mg"   = "≥50% reduction or ≤40 mg",
                "increase"       = "Increase",
                "increase <50%"  = "<50% increase",
                "increase >=50%" = "≥50% increase")

MIN_EVENTS <- c(od = 1, dis = 5)
HORIZON    <- c(od = 30, dis = 365)


# 1. LIST OF ANALYSES ##########################################################
# risk file, PS file (episodes and events), and the outcome variables used for the event counts
# "trX" is replaced by tr2 / tr3
manifest_od <- tribble(
  ~category,                 ~label,                                                                 ~risk_file,                  ~ps_file,                         ~time_var,        ~event_var,
  "Primary analysis",        "First interruption within 30 days of episode initiation",              "risk_trX.rds",              "ps_weight_trX_all.rds",          "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "First interruption more than 30 days after episode initiation",        "sa_risk_trX_GT30D.rds",     "sa_ps_trX_GT30D.rds",            "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "First interruption within 30 days of initiation of first treatment episode", "sa_risk_trX_first.rds", "sa_ps_trX_first.rds",         "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "Interruptions at <80mg of methadone",                                  "sa_risk_trX_dose_lt80.rds", "sa_ps_trX_dose_lt80.rds",        "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "Interruptions at ≥80mg of methadone",                                  "sa_risk_trX_dose_ge80.rds", "sa_ps_trX_dose_ge80.rds",        "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "Restricted to high fentanyl area",                                     "sa_risk_trX_high_fent_area.rds", "sa_ps_trX_high_fent_area.rds", "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "≥1 year of cumulative treatment* dispensing before episode initiation", "sa_risk_trX_cum_oat_1yr.rds", "sa_ps_trX_cum_oat_1yr.rds",   "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "No treatment* dispensing in the 30 days before episode initiation",    "sa_risk_trX_washout30.rds", "sa_ps_trX_washout30.rds",        "time_od_acute",  "sens_od_acute",
  "Sample restriction",      "Alternative trial: Interruption of 4 days",                            "sa_risk_trX_int4d.rds",     "sa_ps_trX_int4d.rds",            "time_od_acute",  "sens_od_acute",
  "Timeline restriction",    "Restricted to fentanyl era (≥ 04/01/2012)",                            "sa_risk_trX_post_fent.rds", "sa_ps_trX_post_fent.rds",        "time_od_acute",  "sens_od_acute",
  "Exposure classification", "5 category dose adjustment",                                           "sa_risk_trX_cat5.rds",      "sa_ps_trX_cat5.rds",             "time_od_acute",  "sens_od_acute",
  "Outcome definition",      "Overdose-related acute care visits or overdose-related death",         "sa_risk_trX_comp_od.rds",   "ps_weight_trX_all.rds",          "time_od_comp",   "sens_od_comp",
  "Outcome definition",      "All-cause acute care visits",                                          "sa_risk_trX_all_acute.rds", "ps_weight_trX_all.rds",          "time_all_acute", "sens_all_acute",
  "Causal contrast",         "Censor at the next interruption of ≥3 days after time zero",           "sa_risk_trX_pp_od.rds",     "ps_weight_trX_all.rds",          "time_od_acute",  "sens_od_acute",
  "Model specification",     "High-dimensional propensity score (hdPS)",                             "sa_risk_trX_hdPS.rds",      "sa_ps_trX_hdPS.rds",             "time_od_acute",  "sens_od_acute",
  "Model specification",     "hdPS with machine learning algorithm",                                 "sa_risk_trX_hdPS_ML.rds",   "sa_ps_trX_hdPS_ML.rds",          "time_od_acute",  "sens_od_acute",
  "Model specification",     "Overlap weights-based analysis",                                       "sa_risk_trX_ow.rds",        "ps_weight_trX_all.rds",          "time_od_acute",  "sens_od_acute",
  "Model specification",     "Cluster-adjusted propensity score model",                              "sa_risk_trX_geo.rds",       "sa_ps_trX_geo.rds",              "time_od_acute",  "sens_od_acute"
)

manifest_dis <- bind_rows(
  manifest_od |> filter(category %in% c("Primary analysis", "Sample restriction",
                                        "Timeline restriction", "Exposure classification")),
  tibble(category = "Outcome definition", label = "No treatment* dispensing for 30 consecutive days",
         risk_file = "sa_risk_trX_discont30.rds", ps_file = "ps_weight_trX_all.rds"),
  manifest_od |> filter(category == "Model specification")
) |>
  mutate(time_var  = if_else(label == "No treatment* dispensing for 30 consecutive days", "time_discont30", "time_discont"),
         event_var = if_else(label == "No treatment* dispensing for 30 consecutive days", "sens_discont30", "sens_discont"))

# primary PS file names differ by trial
ps_name <- function(file, trial) {
  file <- str_replace(file, "trX", trial)
  str_replace(file, "ps_weight_tr2_all.rds", "ps_weight_tr2_34d_all.rds")
}


# 2. ONE ROW BLOCK PER ANALYSIS ################################################
fmt_val <- function(x) ifelse(abs(x) >= 10, sprintf("%.1f", x), sprintf("%.2f", x))
fmt <- function(est, lo, hi) paste0(fmt_val(est), " (", fmt_val(lo), ", ", fmt_val(hi), ")")


one_analysis <- function(m, trial, outcome) {
  risk_path <- paste0(RES_DIR, "Risk/", str_replace(m$risk_file, "trX", trial))
  if (!file.exists(risk_path)) return(NULL)   # e.g. 4-day trial for 5-14 days

  h   <- HORIZON[[outcome]]
  res <- readRDS(risk_path)[[outcome]]$ci
  dat <- readRDS(paste0(RES_DIR, "PScore/", ps_name(m$ps_file, trial)))$data_weights

  if (m$event_var == "sens_od_comp") {
    dat <- dat |> mutate(time_od_comp = pmin(time_od_acute, time_od_death, na.rm = TRUE),
                         sens_od_comp = pmax(sens_od_acute, sens_od_death, na.rm = TRUE))
  }

  counts <- dat |>
    mutate(trt = as.character(trt)) |>
    group_by(trt) |>
    summarise(episodes = n(),
              events   = sum(.data[[m$event_var]] == 1, na.rm = TRUE),
              .groups = "drop")

  suppressed <- min(counts$events) < MIN_EVENTS[[outcome]]

  res$risks |>
    filter(horizon == max(horizon[horizon <= h])) |>
    left_join(res$contrasts |> select(trt, horizon, RD, RD_lower, RD_upper), by = c("trt", "horizon")) |>
    left_join(counts, by = "trt") |>
    mutate(category  = m$category,
           analysis  = m$label,
           strategy  = TRT_LABELS[trt],
           risk_95ci = if (suppressed) "Not estimated (too few events)" else fmt(100 * risk, 100 * risk_lower, 100 * risk_upper),
           rd_95ci   = case_when(suppressed ~ "",
                                 trt == "no reversion" ~ "Reference",
                                 TRUE ~ fmt(100 * RD, 100 * RD_lower, 100 * RD_upper))) |>
    arrange(match(trt, names(TRT_LABELS))) |>
    select(category, analysis, strategy, episodes, events, risk_95ci, rd_95ci)
}

make_table <- function(manifest, trial, outcome) {
  map_dfr(seq_len(nrow(manifest)), ~ one_analysis(manifest[.x, ], trial, outcome))
}

etab4 <- make_table(manifest_od,  "tr2", "od")
etab5 <- make_table(manifest_od,  "tr3", "od")
etab6 <- make_table(manifest_dis, "tr2", "dis")
etab7 <- make_table(manifest_dis, "tr3", "dis")


# 3. EXCEL #####################################################################
write.xlsx(list("eTable4_OD_3-4d"   = etab4,
                "eTable5_OD_5-14d"  = etab5,
                "eTable6_DIS_3-4d"  = etab6,
                "eTable7_DIS_5-14d" = etab7),
           file = paste0(OUT_DIR, "sa_eTables_4_7.xlsx"), overwrite = TRUE)


# 4. WORD ######################################################################
make_ft <- function(tab, risk_head, rd_head) {
  d <- tab |>
    group_by(category, analysis) |>
    mutate(analysis = if_else(row_number() == 1, analysis, "")) |>
    ungroup()

  # one header row per category
  d <- d |>
    group_split(category = factor(category, levels = unique(tab$category))) |>
    map_dfr(~ bind_rows(tibble(analysis = as.character(.x$category[1])), .x |> mutate(category = as.character(category)))) |>
    transmute(`Sensitivity analysis` = analysis,
              `Dose adjustment strategy` = coalesce(strategy, ""),
              `Number of episodes reinitiated` = if_else(is.na(episodes), "", format(episodes, big.mark = ",")),
              !!risk_head := coalesce(risk_95ci, ""),
              !!rd_head   := coalesce(rd_95ci, ""))

  cat_rows <- which(d$`Dose adjustment strategy` == "" & d$`Sensitivity analysis` %in% unique(tab$category))

  flextable(d) |>
    theme_booktabs() |>
    font(fontname = "Arial", part = "all") |>
    fontsize(size = 8.5, part = "all") |>
    bold(part = "header") |>
    bold(i = cat_rows, part = "body") |>
    bg(i = cat_rows, bg = "#D9E2F3", part = "body") |>
    align(j = 3:5, align = "center", part = "all") |>
    width(j = 1:5, width = c(2.4, 1.6, 1.1, 1.6, 2.0))
}

landscape <- prop_section(page_size = page_size(orient = "landscape"),
                          page_margins = page_mar(top = 0.55, bottom = 0.55, left = 0.55, right = 0.55))

doc <- read_docx() |>
  body_add_par("eTable 4. Overdose-related acute care visits, interruptions of 3-4 days", style = "heading 1") |>
  body_add_flextable(make_ft(etab4, "Standardized 1-month risk, % (95% CI)", "1-month risk difference, % (95% CI)")) |>
  body_add_break() |>
  body_add_par("eTable 5. Overdose-related acute care visits, interruptions of 5-14 days", style = "heading 1") |>
  body_add_flextable(make_ft(etab5, "Standardized 1-month risk, % (95% CI)", "1-month risk difference, % (95% CI)")) |>
  body_add_break() |>
  body_add_par("eTable 6. Treatment discontinuation, interruptions of 3-4 days", style = "heading 1") |>
  body_add_flextable(make_ft(etab6, "Standardized 12-month risk, % (95% CI)", "12-month risk difference, % (95% CI)")) |>
  body_add_break() |>
  body_add_par("eTable 7. Treatment discontinuation, interruptions of 5-14 days", style = "heading 1") |>
  body_add_flextable(make_ft(etab7, "Standardized 12-month risk, % (95% CI)", "12-month risk difference, % (95% CI)")) |>
  body_set_default_section(landscape)

print(doc, target = paste0(OUT_DIR, "sa_eTables_4_7.docx"))
