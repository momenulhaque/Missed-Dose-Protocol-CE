library(tidyverse)
library(forestploter)
library(grid)

# 1. PATHS AND DATA ############################################################
RES_DIR <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"

risk_tr2 <- readRDS(paste0(RES_DIR, "Risk/", "risk_tr2.rds"))
risk_tr3 <- readRDS(paste0(RES_DIR, "Risk/", "risk_tr3.rds"))

dat_tr2 <- readRDS(paste0(RES_DIR, "PScore/", "ps_weight_tr2_34d_all.rds"))$data_weights
dat_tr3 <- readRDS(paste0(RES_DIR, "PScore/", "ps_weight_tr3_all.rds"))$data_weights

# x-axis of the risk-difference panel (check after the new results are in)
XLIM_OD   <- c(-2.01, 2.5)
TICKS_OD  <- c(-2, -1, 0, 1, 2)
XLIM_DIS  <- c(-15, 15)
TICKS_DIS <- c(-15, -10, -5, 0, 5, 10, 15)


# 2. HELPER FUNCTIONS ##########################################################
TRT_LABELS <- c("no reversion" = "No dose change",
                "1-<50%"       = "<50% reduction",
                ">=50%/<=40mg" = "≥50% reduction or ≤40mg",
                "increase"     = "Dose increase")

trt_colors <- c("No dose change"          = "black",
                "<50% reduction"          = "#2CA02C",
                "≥50% reduction or ≤40mg" = "#FF7F0E",
                "Dose increase"           = "#D62728")

fmt_val <- function(x) ifelse(abs(x) >= 10, sprintf("%.1f", x), sprintf("%.2f", x))

# one block of rows (4 strategies) for one trial
extract_rd_data <- function(risk_obj, dat_weights, max_time, int_label) {

  counts <- dat_weights |> count(trt, name = "Episode") |> mutate(trt = as.character(trt))

  risks <- risk_obj$risks |>
    filter(horizon == max_time) |>
    mutate(abs_risk_disp = paste0(fmt_val(100 * risk), " (", fmt_val(100 * risk_lower), ", ",
                                  fmt_val(100 * risk_upper), ")")) |>
    select(trt, abs_risk_disp)

  contrasts <- risk_obj$contrasts |>
    filter(horizon == max_time) |>
    mutate(rd_pct = 100 * RD, rd_lower_pct = 100 * RD_lower, rd_upper_pct = 100 * RD_upper,
           rd_disp = paste0(fmt_val(rd_pct), " (", fmt_val(rd_lower_pct), ", ", fmt_val(rd_upper_pct), ")")) |>
    select(trt, rd_pct, rd_lower_pct, rd_upper_pct, rd_disp)

  counts |>
    left_join(risks, by = "trt") |>
    left_join(contrasts, by = "trt") |>
    arrange(match(trt, names(TRT_LABELS))) |>
    mutate(rd_disp      = if_else(trt == "no reversion", "Reference", rd_disp),
           trt          = TRT_LABELS[trt],
           Interruption = if_else(row_number() == 1, int_label, ""))
}

make_forest <- function(plot_data, time_label, xlim, ticks_at) {
  risk_col <- paste0("Standardized risk (%) at\n", time_label, " (95% CI)")
  rd_col   <- paste0("Risk difference (%) at ", time_label, " (95% CI)")

  tab <- plot_data |>
    transmute(`Interruption\nduration`             = Interruption,
              `Dose adjustment\nafter interruption` = trt,
              `Number of episodes\nreinitiated, n`  = Episode,
              !!risk_col := abs_risk_disp,
              ` `        = rd_disp,
              !!rd_col   := paste(rep(" ", 16), collapse = " "))

  p <- forest(tab,
              est = plot_data$rd_pct, lower = plot_data$rd_lower_pct, upper = plot_data$rd_upper_pct,
              ci_column = 6, ref_line = 0, x_trans = "none", xlim = xlim, ticks_at = ticks_at,
              xlab = "Risk difference (%)",
              theme = forest_theme(base_size = 14, ci_pch = 15, ci_lwd = 1.7, ci_Theight = 0.2,
                                   refline_gp = gpar(lwd = 1, lty = "dashed", col = "red"),
                                   xlab_adjust = c("refline", "center")))

  p <- edit_plot(p, col = 1:2, part = "header", hjust = 0, x = unit(0, "npc"))
  p <- edit_plot(p, col = 1:2, part = "body", hjust = 0, x = unit(0, "npc"))
  p <- edit_plot(p, col = 3:4, part = "header", hjust = 0.5, x = unit(0.5, "npc"))
  p <- edit_plot(p, col = 3:4, part = "body", hjust = 0.5, x = unit(0.5, "npc"))
  p <- edit_plot(p, col = 5, part = "header", hjust = 0.5, x = unit(0.4, "npc"))
  p <- edit_plot(p, col = 5, part = "body", hjust = 0, x = unit(0.1, "npc"))
  p <- edit_plot(p, col = 6, part = "header", hjust = 0.5, x = unit(0.15, "npc"))
  p <- edit_plot(p, col = 6, part = "body", hjust = 0, x = unit(0.1, "npc"))

  for (i in which(plot_data$trt != "No dose change")) {
    col_i <- trt_colors[plot_data$trt[i]]
    p <- edit_plot(p, row = i, col = 6, which = "ci", gp = gpar(col = col_i, fill = col_i, cex = 1.2))
  }
  p
}


# 3. FIGURE 2: OVERDOSE AT 1 MONTH #############################################
plot_data_od <- bind_rows(
  extract_rd_data(risk_tr2$od$ci, dat_tr2, 30, "3-4 days"),
  extract_rd_data(risk_tr3$od$ci, dat_tr3, 30, "5-14 days")
) |>
  mutate(across(c(rd_pct, rd_lower_pct, rd_upper_pct), ~ if_else(trt == "No dose change", NA_real_, .x)))

p_od <- make_forest(plot_data_od, "1 month", XLIM_OD, TICKS_OD)

jpeg(paste0(RES_DIR, "Figures/", "Figure2_OD_RD.jpg"), width = 5500, height = 1500, res = 400)
print(p_od)
dev.off()


# 4. FIGURE 3: DISCONTINUATION AT 12 MONTHS ####################################
plot_data_dis <- bind_rows(
  extract_rd_data(risk_tr2$dis$ci, dat_tr2, 365, "3-4 days"),
  extract_rd_data(risk_tr3$dis$ci, dat_tr3, 365, "5-14 days")
) |>
  mutate(across(c(rd_pct, rd_lower_pct, rd_upper_pct), ~ if_else(trt == "No dose change", NA_real_, .x)))

p_dis <- make_forest(plot_data_dis, "12 months", XLIM_DIS, TICKS_DIS)

jpeg(paste0(RES_DIR, "Figures/", "Figure3_DIS_RD.jpg"), width = 5600, height = 1500, res = 400)
print(p_dis)
dev.off()

