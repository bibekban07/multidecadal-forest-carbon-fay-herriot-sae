# ==============================================================================
# Script: 03_export_final_oup_figures.R
# Purpose: Export ALL manuscript figures reproducible from Stage 2 results/
#          in OUP Forestry format (PDF, SVG, 600 DPI PNG, no embedded titles).
#          Figures: Fig 3, Fig 4, Fig 5, Fig S2, Fig S3, Fig S4.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
  library(sf)
  library(scales)
  library(svglite)
})

# Resolve repository root (Carbon_flux_Shawnee/) from Scripts/
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getSourceEditorContext()$path
  if (nzchar(script_path)) setwd(dirname(dirname(script_path)))
}
if (!file.exists(file.path("results", "FH_EBLUP_Decadal_Carbon_Estimates_Long.csv")) &&
    dir.exists("C:/Github_Repos/Carbon_flux_Shawnee")) {
  setwd("C:/Github_Repos/Carbon_flux_Shawnee")
}

res_dir <- "results"
fig_dir <- file.path("results", "figures")
hex_shp <- file.path("Data", "Hexagon_Domains_UTM16N.shp")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

df_long <- read_csv(file.path(res_dir, "FH_EBLUP_Decadal_Carbon_Estimates_Long.csv"), show_col_types = FALSE)
df_wide <- read_csv(file.path(res_dir, "FH_Decadal_Carbon_Flux_2003_2024_Final.csv"), show_col_types = FALSE)

hex_sf <- st_read(hex_shp, quiet = TRUE)
if (st_crs(hex_sf)$epsg != 32616) hex_sf <- st_transform(hex_sf, 32616)

# ------------------------------------------------------------------------------
# Export Helper (PDF, SVG, PNG 600 DPI)
# ------------------------------------------------------------------------------
save_oup_formats <- function(plot_obj, filename_base, width, height) {
  ggsave(file.path(fig_dir, paste0(filename_base, ".pdf")),
         plot = plot_obj, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(filename_base, ".svg")),
         plot = plot_obj, width = width, height = height, device = "svg")
  ggsave(file.path(fig_dir, paste0(filename_base, ".png")),
         plot = plot_obj, width = width, height = height, dpi = 600)
  cat(sprintf("  [Exported PDF / SVG / PNG] %s\n", filename_base))
}

# ------------------------------------------------------------------------------
# Clean OUP Themes (No Titles / Subtitles)
# ------------------------------------------------------------------------------
theme_oup_plot <- theme_bw(base_size = 11) +
  theme(
    text             = element_text(color = "black"),
    axis.title       = element_text(face = "bold", size = 11),
    axis.text        = element_text(size = 9.5, color = "black"),
    plot.title       = element_text(face = "bold", size = 10.5, hjust = 0),
    panel.grid.minor = element_blank(),
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    legend.title     = element_text(face = "bold", size = 9.5),
    legend.text      = element_text(size = 8.5),
    plot.margin      = margin(6, 8, 6, 6)
  )

theme_oup_map <- theme_oup_plot +
  theme(
    axis.text        = element_blank(),
    axis.ticks       = element_blank(),
    axis.title       = element_blank(),
    panel.grid       = element_blank(),
    strip.background = element_rect(fill = "gray92", color = "black", linewidth = 0.7),
    strip.text       = element_text(face = "bold", size = 10.5),
    legend.position  = "right"
  )

# ------------------------------------------------------------------------------
# 1. FIGURE 3: 4-Panel SAE Performance & Diagnostics
# ------------------------------------------------------------------------------
df_perf <- df_long %>%
  filter(!is.na(Direct_Carbon_Mg_Ha) & !is.na(Direct_Variance_Ha) & Direct_Variance_Ha > 0) %>%
  mutate(
    CV_Direct_Percent = (sqrt(Direct_Variance_Ha) / Direct_Carbon_Mg_Ha) * 100,
    VRF               = Direct_Variance_Ha / MSE_EBLUP,
    Std_Residual      = (Direct_Carbon_Mg_Ha - EBLUP_Carbon_Mg_Ha) / sqrt(Direct_Variance_Ha)
  )

p3_a <- ggplot(df_perf, aes(x = Direct_Carbon_Mg_Ha, y = EBLUP_Carbon_Mg_Ha, color = as.factor(EPOCH))) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40", linewidth = 0.8) +
  geom_point(alpha = 0.75, size = 2.0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  scale_color_viridis_d(name = "Epoch", option = "D") +
  labs(title = "(a)",
       x = expression(bold(paste("Direct FIA Carbon Density (Mg C ", ha^-1, ")"))),
       y = expression(bold(paste("Fay-Herriot EBLUP (Mg C ", ha^-1, ")")))) +
  theme_oup_plot +
  theme(legend.position = c(0.16, 0.76), legend.background = element_rect(fill = alpha("white", 0.75)))

cv_long <- df_perf %>%
  dplyr::select(DOMAIN_ID, EPOCH, Direct = CV_Direct_Percent, EBLUP = CV_EBLUP_Percent) %>%
  pivot_longer(cols = c(Direct, EBLUP), names_to = "Estimator", values_to = "CV")

p3_b <- ggplot(cv_long, aes(x = as.factor(EPOCH), y = CV, fill = Estimator)) +
  geom_boxplot(outlier.size = 1.0, alpha = 0.85, position = position_dodge(0.75), width = 0.6) +
  scale_fill_manual(values = c("Direct" = "#E69F00", "EBLUP" = "#0072B2")) +
  labs(title = "(b)", x = "Inventory Epoch", y = "Coefficient of Variation (%)") +
  coord_cartesian(ylim = c(0, 80)) +
  theme_oup_plot +
  theme(legend.position = c(0.82, 0.84), legend.background = element_rect(fill = alpha("white", 0.75)))

p3_c <- ggplot(df_perf, aes(x = as.factor(EPOCH), y = VRF, fill = as.factor(EPOCH))) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "firebrick", linewidth = 0.8) +
  geom_boxplot(alpha = 0.85, width = 0.5, outlier.size = 1.0) +
  scale_fill_viridis_d(option = "D", guide = "none") +
  labs(title = "(c)", x = "Inventory Epoch",
       y = expression(bold(paste("VRF (", psi[d], " / ", MSE[d], ")")))) +
  coord_cartesian(ylim = c(0.8, 4.0)) +
  theme_oup_plot

p3_d <- ggplot(df_perf, aes(sample = Std_Residual)) +
  stat_qq(size = 1.7, color = "#0072B2", alpha = 0.7) +
  stat_qq_line(color = "black", linetype = "dashed", linewidth = 0.8) +
  labs(title = "(d)", x = "Theoretical Quantiles", y = "Standardized Residuals") +
  theme_oup_plot

fig3_diag <- grid.arrange(p3_a, p3_b, p3_c, p3_d, ncol = 2)
save_oup_formats(fig3_diag, "Figure3_SAE_Performance_and_Diagnostics", width = 10.5, height = 8.8)

# ------------------------------------------------------------------------------
# 2. FIGURE 4: 4-Panel Carbon Density Map (2003–2024)
# ------------------------------------------------------------------------------
epoch_labels <- c("2003" = "(a) 2003", "2009" = "(b) 2009", "2019" = "(c) 2019", "2024" = "(d) 2024")
hex_density_sf <- hex_sf %>%
  left_join(df_long, by = "DOMAIN_ID") %>%
  mutate(Epoch_Label = factor(epoch_labels[as.character(EPOCH)], levels = unname(epoch_labels)))

fig4_density <- ggplot(hex_density_sf) +
  geom_sf(aes(fill = EBLUP_Carbon_Mg_Ha), color = "gray30", linewidth = 0.2) +
  scale_fill_viridis_c(
    name   = expression(bold(paste("Mg C ", ha^-1))),
    option = "viridis",
    limits = c(20, 140),
    oob    = squish,
    breaks = c(20, 50, 80, 110, 140),
    labels = c("≤ 20", "50", "80", "110", "≥ 140")
  ) +
  facet_wrap(~ Epoch_Label, ncol = 2) +
  theme_oup_map

save_oup_formats(fig4_density, "Figure4_Decadal_Carbon_Density_4Panel", width = 10.0, height = 8.0)

# ------------------------------------------------------------------------------
# 3. FIGURE 5: 4-Panel Carbon Flux Map (2003–2024)
# ------------------------------------------------------------------------------
interval_levels <- c(
  "(a) 2003–2009 (Derecho Impact)",
  "(b) 2009–2019 (Regeneration Phase)",
  "(c) 2019–2024 (Contemporary Sink)",
  "(d) Net 2003–2024 (Multidecadal Net)"
)

hex_flux_sf <- hex_sf %>%
  left_join(
    df_wide %>%
      dplyr::select(
        DOMAIN_ID,
        `(a) 2003–2009 (Derecho Impact)`      = Flux_2003_2009_Mg_Ha,
        `(b) 2009–2019 (Regeneration Phase)`  = Flux_2009_2019_Mg_Ha,
        `(c) 2019–2024 (Contemporary Sink)`   = Flux_2019_2024_Mg_Ha,
        `(d) Net 2003–2024 (Multidecadal Net)` = Net_Change_2003_2024_Mg_Ha
      ) %>%
      pivot_longer(cols = -DOMAIN_ID, names_to = "Interval", values_to = "Flux_Mg_Ha") %>%
      mutate(Interval = factor(Interval, levels = interval_levels)),
    by = "DOMAIN_ID"
  )

fig5_flux <- ggplot(hex_flux_sf) +
  geom_sf(aes(fill = Flux_Mg_Ha), color = "gray35", linewidth = 0.22) +
  scale_fill_gradient2(
    name     = expression(bold(paste("Flux\n(Mg C ", ha^-1, ")"))),
    low      = "#D73027",
    mid      = "#FFFFBF",
    high     = "#1A9850",
    midpoint = 0,
    limits   = c(-35, 45),
    oob      = squish,
    breaks   = c(-30, -15, 0, 15, 30, 45),
    labels   = c("≤ -30", "-15", "0", "+15", "+30", "≥ +45")
  ) +
  facet_wrap(~ Interval, ncol = 2) +
  theme_oup_map

save_oup_formats(fig5_flux, "Figure5_Decadal_Carbon_Flux_4Panel", width = 10.5, height = 8.2)

# ------------------------------------------------------------------------------
# 4. FIGURE S2: Shrinkage Weight (Gamma) for Sampled Domains
# ------------------------------------------------------------------------------
figS2_gamma <- df_long %>%
  filter(!is.na(Direct_Carbon_Mg_Ha) & Direct_Variance_Ha > 0) %>%
  ggplot(aes(x = as.factor(EPOCH), y = Gamma_Weight, fill = as.factor(EPOCH))) +
  geom_violin(alpha = 0.4, trim = TRUE) +
  geom_boxplot(width = 0.25, outlier.size = 1.2, alpha = 0.85, color = "black") +
  scale_fill_viridis_d(option = "C", guide = "none") +
  labs(x = "Inventory Epoch", y = expression(bold(paste("Shrinkage Factor (", gamma[dt], ")")))) +
  coord_cartesian(ylim = c(0.4, 1.0)) +
  theme_oup_plot

save_oup_formats(figS2_gamma, "FigureS2_Shrinkage_Weight_Gamma_Sampled", width = 8.0, height = 5.0)

# ------------------------------------------------------------------------------
# 5. FIGURE S3: Regional Total Carbon Stock Trajectory (Tg C)
# ------------------------------------------------------------------------------
stock_summary <- data.frame(
  Epoch = c(2003, 2009, 2019, 2024),
  Total_Carbon_Tg = c(
    sum(df_wide$Tg_2003, na.rm = TRUE),
    sum(df_wide$Tg_2009, na.rm = TRUE),
    sum(df_wide$Tg_2019, na.rm = TRUE),
    sum(df_wide$Tg_2024, na.rm = TRUE)
  )
)

figS3_stock <- ggplot(stock_summary, aes(x = Epoch, y = Total_Carbon_Tg)) +
  geom_line(color = "#0072B2", linewidth = 1.3) +
  geom_point(color = "#D55E00", size = 4.0) +
  geom_text(aes(label = sprintf("%.2f Tg C", Total_Carbon_Tg)),
            vjust = -1.2, fontface = "bold", size = 3.6) +
  scale_x_continuous(breaks = c(2003, 2009, 2019, 2024), limits = c(2001, 2026)) +
  scale_y_continuous(limits = c(min(stock_summary$Total_Carbon_Tg) * 0.92,
                                max(stock_summary$Total_Carbon_Tg) * 1.08)) +
  labs(x = "Inventory Epoch", y = "Total Aboveground Carbon Stock (Tg C)") +
  theme_oup_plot

save_oup_formats(figS3_stock, "FigureS3_Regional_Carbon_Stock_Trajectory", width = 7.5, height = 4.8)

# ------------------------------------------------------------------------------
# 6. FIGURE S4: Decadal Flux Distributions (Display-Clipped)
# ------------------------------------------------------------------------------
figS4_flux_dist <- df_wide %>%
  dplyr::select(
    DOMAIN_ID,
    `2003–2009`     = Flux_2003_2009_Mg_Ha,
    `2009–2019`     = Flux_2009_2019_Mg_Ha,
    `2019–2024`     = Flux_2019_2024_Mg_Ha,
    `Net 2003–2024` = Net_Change_2003_2024_Mg_Ha
  ) %>%
  pivot_longer(cols = -DOMAIN_ID, names_to = "Interval", values_to = "Flux_Mg_Ha") %>%
  ggplot(aes(x = Interval, y = Flux_Mg_Ha, fill = Interval)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray25", linewidth = 0.7) +
  geom_violin(alpha = 0.35, trim = FALSE) +
  geom_boxplot(width = 0.22, outlier.size = 1.2, alpha = 0.85, color = "black") +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Observation Interval",
       y = expression(bold(paste("Carbon Density Flux (Mg C ", ha^-1, ")")))) +
  coord_cartesian(ylim = c(-45, 65)) +
  theme_oup_plot +
  theme(legend.position = "none")

save_oup_formats(figS4_flux_dist, "FigureS4_Decadal_Carbon_Flux_Distributions", width = 8.5, height = 5.2)

cat("\n[COMPLETE] All 18 OUP figure files (6 figures x PDF/SVG/PNG) exported to results/figures/\n")