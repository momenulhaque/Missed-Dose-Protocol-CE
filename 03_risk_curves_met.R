library(tidyverse)
library(patchwork)
library(cowplot)
library(grid)

# 1. PATHS & OUTPUT FILES
RES_DIR <- "H:/GitHub/Missed-Dose-Protocols-PRI/R3 Folder/Results/"
FIG_DIR <- paste0(RES_DIR, "Figures/")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

OD_FILE  <- paste0(FIG_DIR, "Adjusted_Risk_OD_Combined.jpg")
DIS_FILE <- paste0(FIG_DIR, "Adjusted_Risk_Discont_Combined.jpg")

# 2. LOAD DATA OBJECTS
risk_tr2 <- readRDS(paste0(RES_DIR, "Risk/risk_tr2.rds"))
risk_tr3 <- readRDS(paste0(RES_DIR, "Risk/risk_tr3.rds"))

dat_tr2 <- readRDS(paste0(RES_DIR, "PScore/ps_weight_tr2_34d_all.rds"))
dat_tr3 <- readRDS(paste0(RES_DIR, "PScore/ps_weight_tr3_all.rds"))

# 3. SETTINGS & CONSTANTS
TRT_LABELS <- c("No dose change", "<50% reduction", "\u226550% reduction or \u226440mg", "Dose increase")
trt_colors_km    <- c("No dose change" = "#000000", "<50% reduction" = "#2CA02C", "\u226550% reduction or \u226440mg" = "#FF7F0E", "Dose increase" = "#D62728")
trt_linetypes_km <- c("No dose change" = "solid",   "<50% reduction" = "dashed",  "\u226550% reduction or \u226440mg" = "dotted",  "Dose increase" = "dotdash")

breaks_x <- c(0, 30, 90, 180, 270, 365)
FIG_FONT <- "sans"
CURVE_TABLE_SPACER <- 0.22
X_MIN <- -28; X_MAX <- 383
OD_Y_MAX <- 0.25; OD_Y_INT <- 0.05
DIS_Y_MAX <- 1.00; DIS_Y_INT <- 0.20

# 4. HELPER FUNCTIONS
prep_adj_curve <- function(risk_obj) {
  if (is.null(risk_obj$risks)) stop("Supplied object lacks $risks.")
  curve_df <- risk_obj$risks %>%
    transmute(
      horizon = as.numeric(horizon), risk = as.numeric(risk),
      trt_label = factor(recode(as.character(trt),
                                "no reversion" = "No dose change", "1-<50%" = "<50% reduction",
                                ">=50%/<=40mg" = "\u226550% reduction or \u226440mg", "increase" = "Dose increase"
      ), levels = TRT_LABELS)
    ) %>% filter(!is.na(horizon), !is.na(trt_label))
  
  missing_day0 <- setdiff(TRT_LABELS, curve_df %>% filter(horizon == 0) %>% pull(trt_label) %>% as.character())
  day0_rows <- tibble(horizon = 0, risk = 0, trt_label = factor(missing_day0, levels = TRT_LABELS))
  
  bind_rows(curve_df, day0_rows) %>% distinct(trt_label, horizon, .keep_all = TRUE) %>% arrange(trt_label, horizon)
}

extract_data_weights <- function(dat_obj) {
  if (is.list(dat_obj) && "data_weights" %in% names(dat_obj)) return(dat_obj$data_weights)
  if (is.data.frame(dat_obj)) return(dat_obj)
  stop("Invalid PS object.")
}

build_at_risk_table <- function(dat, time_var, show_strategy_names = TRUE, show_table_title = TRUE) {
  dat_clean <- extract_data_weights(dat) %>%
    filter(!is.na(trt), !is.na(.data[[time_var]])) %>%
    mutate(trt_label = factor(recode(as.character(trt),
                                     "no reversion" = "No dose change", "1-<50%" = "<50% reduction",
                                     ">=50%/<=40mg" = "\u226550% reduction or \u226440mg", "increase" = "Dose increase"
    ), levels = TRT_LABELS)) %>% filter(!is.na(trt_label))
  
  arm_counts <- map_dfr(breaks_x, ~ dat_clean %>% group_by(trt_label) %>%
                          summarise(time = .x, raw_count = if (.x == 0) n() else sum(.data[[time_var]] >= .x, na.rm = TRUE), .groups = "drop"))
  
  total_counts <- map_dfr(breaks_x, ~ tibble(trt_label = "Total episodes", time = .x,
                                             raw_count = if (.x == 0) nrow(dat_clean) else sum(dat_clean[[time_var]] >= .x, na.rm = TRUE)))
  
  at_risk_df <- bind_rows(arm_counts, total_counts) %>%
    mutate(
      trt_label = factor(as.character(trt_label), levels = rev(c(TRT_LABELS, "Total episodes"))),
      label_text = case_when(is.na(raw_count) ~ "", raw_count == 0 ~ "0", raw_count < 10 ~ "<10", TRUE ~ scales::comma(raw_count, accuracy = 1)),
      total_row = (as.character(trt_label) == "Total episodes")
    )
  
  ggplot(at_risk_df, aes(x = time, y = trt_label, label = label_text)) +
    geom_text(aes(fontface = ifelse(total_row, "bold", "plain"),
                  hjust = ifelse(time == 0, 0.8, ifelse(time == 30, 0.4, 0.5))),
              size = 5, family = FIG_FONT, color = "black") +
    scale_x_continuous(breaks = breaks_x, expand = c(0, 0)) +
    scale_y_discrete(
      drop = FALSE, 
      expand = c(0.008, 0.008),
      labels = function(labs) {
        lapply(labs, function(x) if (x == "Total episodes") expression(bold("Total episodes"))[[1]] else x)
      }
    ) +
    coord_cartesian(xlim = c(X_MIN, X_MAX), clip = "off") +
    labs(
      x = NULL, y = NULL, 
      title = if (show_table_title) "Number of episodes at risk during follow-up" else " "
    ) +
    theme_minimal(base_size = 12, base_family = FIG_FONT) +
    theme(
      panel.grid = element_blank(), axis.line = element_blank(), axis.ticks = element_blank(),
      axis.text.x = element_blank(), axis.title = element_blank(),
      axis.text.y = if (show_strategy_names) element_text(color = "black", size = 15, family = FIG_FONT, margin = ggplot2::margin(r = 5, unit = "pt")) else element_blank(),
      plot.title = element_text(
        color = if (show_table_title) "black" else "transparent", 
        size = 15, face = "bold", family = FIG_FONT, hjust = 0, 
        margin = ggplot2::margin(b = 10, unit = "pt")
      ),
      plot.margin = ggplot2::margin(t = 0, r = 22, b = 0, l = if (show_strategy_names) 22 else 10, unit = "pt")
    )
}

plot_adj_curve <- function(df, y_max, y_interval, show_30d = TRUE, y_lab = "Standardized risk (%)", title_nm = NULL) {
  y_breaks <- sort(unique(c(seq(0, y_max, by = y_interval), y_max)))
  
  p <- ggplot(df, aes(x = horizon, y = risk, color = trt_label, linetype = trt_label, group = trt_label)) +
    geom_line(linewidth = 1.40, lineend = "round", linejoin = "round") +
    scale_x_continuous(breaks = breaks_x, expand = c(0, 0)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = y_breaks, expand = expansion(mult = c(0, 0.02))) +
    scale_color_manual(values = trt_colors_km, breaks = TRT_LABELS, limits = TRT_LABELS, drop = FALSE) +
    scale_linetype_manual(values = trt_linetypes_km, breaks = TRT_LABELS, limits = TRT_LABELS, drop = FALSE) +
    coord_cartesian(xlim = c(X_MIN, X_MAX), ylim = c(0, y_max), clip = "off") +
    labs(title = title_nm, x = "Days since time zero", y = y_lab, color = NULL, linetype = NULL) +
    theme_minimal(base_size = 15, base_family = FIG_FONT) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey90", linewidth = 0.40),
      axis.line = element_line(color = "black", linewidth = 0.85),
      axis.ticks = element_line(color = "black", linewidth = 0.85),
      axis.ticks.length = grid::unit(0.20, "cm"),
      axis.text = element_text(color = "black", size = 15, family = FIG_FONT),
      axis.title.x = element_text(color = "black", size = 17, family = FIG_FONT, margin = ggplot2::margin(t = 8, unit = "pt")),
      axis.title.y = element_text(color = "black", size = 17, family = FIG_FONT, margin = ggplot2::margin(r = 8, unit = "pt")),
      plot.title = element_text(color = "black", size = 18, face = "bold", family = FIG_FONT, hjust = 0.5, lineheight = 1.05, margin = ggplot2::margin(t = 2, b = 9, unit = "pt")),
      legend.position = "none",
      plot.margin = ggplot2::margin(t = 12, r = 22, b = 0, l = 22, unit = "pt")
    )
  if (show_30d) p <- p + geom_vline(xintercept = 30, linetype = "dashed", color = "grey50", linewidth = 0.90)
  p
}

# 5. PREPARE CURVE DATA
df_od_tr2  <- prep_adj_curve(risk_tr2$od$curve)
df_od_tr3  <- prep_adj_curve(risk_tr3$od$curve)
df_dis_tr2 <- prep_adj_curve(risk_tr2$dis$curve)
df_dis_tr3 <- prep_adj_curve(risk_tr3$dis$curve)

# 6. GENERATE CURVES & RISK TABLES
p_od_tr2 <- plot_adj_curve(df_od_tr2, OD_Y_MAX, OD_Y_INT, TRUE, "Standardized risk (%)", "Interruptions of 3-4 days")
p_od_tr3 <- plot_adj_curve(df_od_tr3, OD_Y_MAX, OD_Y_INT, TRUE, "Standardized risk (%)", "Interruptions of 5-14 days")
t_od_tr2 <- build_at_risk_table(dat_tr2, "time_od_acute", TRUE, TRUE)
t_od_tr3 <- build_at_risk_table(dat_tr3, "time_od_acute", TRUE, TRUE)

p_dis_tr2 <- plot_adj_curve(df_dis_tr2, DIS_Y_MAX, DIS_Y_INT, FALSE, "Standardized risk (%)", "Interruptions of 3-4 days")
p_dis_tr3 <- plot_adj_curve(df_dis_tr3, DIS_Y_MAX, DIS_Y_INT, FALSE, "Standardized risk (%)", "Interruptions of 5-14 days")
t_dis_tr2 <- build_at_risk_table(dat_tr2, "time_discont", TRUE, TRUE)
t_dis_tr3 <- build_at_risk_table(dat_tr3, "time_discont", TRUE, TRUE)

# 7. SHARED LEGEND
legend_plot <- ggplot(df_od_tr2, aes(x = horizon, y = risk, color = trt_label, linetype = trt_label, group = trt_label)) +
  geom_line(linewidth = 1.40, lineend = "round") +
  scale_color_manual(values = trt_colors_km, breaks = TRT_LABELS, limits = TRT_LABELS, drop = FALSE) +
  scale_linetype_manual(values = trt_linetypes_km, breaks = TRT_LABELS, limits = TRT_LABELS, drop = FALSE) +
  labs(color = NULL, linetype = NULL) + theme_void(base_family = FIG_FONT) +
  theme(
    legend.position = "bottom", legend.justification = "center", legend.box = "horizontal",
    legend.title = element_blank(), legend.text = element_text(color = "black", size = 15, family = FIG_FONT),
    legend.key.width = grid::unit(2.4, "cm"), legend.key.height = grid::unit(0.45, "cm"),
    legend.spacing.x = grid::unit(0.35, "cm"), legend.margin = ggplot2::margin(t = 5, unit = "pt")
  )
shared_legend <- cowplot::get_legend(legend_plot)

# 8. BUILD SUBPANELS & COMBINED FIGURES
build_curve_table_panel <- function(p_curve, p_table, spacer_height = CURVE_TABLE_SPACER) {
  p_spacer <- ggplot() + theme_void() + theme(plot.margin = ggplot2::margin(t = 0, r = 0, b = 0, l = 0, unit = "pt"))
  patchwork::wrap_plots(list(p_curve, p_spacer, p_table), ncol = 1, heights = c(5.15, spacer_height, 1.25))
}

panel_od_tr2  <- build_curve_table_panel(p_od_tr2,  t_od_tr2)
panel_od_tr3  <- build_curve_table_panel(p_od_tr3,  t_od_tr3)
panel_dis_tr2 <- build_curve_table_panel(p_dis_tr2, t_dis_tr2)
panel_dis_tr3 <- build_curve_table_panel(p_dis_tr3, t_dis_tr3)

build_combined_figure <- function(panel1, panel2, legend) {
  top_row    <- cowplot::plot_grid(panel1, ncol = 1, align = "h", axis = "tb")
  bottom_row <- cowplot::plot_grid(panel2, ncol = 1, align = "h", axis = "tb")
  main_grid  <- cowplot::plot_grid(top_row, bottom_row, ncol = 1, align = "v", axis = "lr", rel_heights = c(1, 1))
  
  cowplot::plot_grid(main_grid, legend, ncol = 1, rel_heights = c(1, 0.07))
}

od_combined  <- build_combined_figure(panel_od_tr2, panel_od_tr3, shared_legend)
dis_combined <- build_combined_figure(panel_dis_tr2, panel_dis_tr3, shared_legend)

save_figure <- function(plot_obj, filepath) {
  jpeg(filename = filepath, width = 3700, height = 4400, res = 300, quality = 75, bg = "white")
  print(plot_obj)
  dev.off()
}

save_figure(od_combined, OD_FILE)
save_figure(dis_combined, DIS_FILE)