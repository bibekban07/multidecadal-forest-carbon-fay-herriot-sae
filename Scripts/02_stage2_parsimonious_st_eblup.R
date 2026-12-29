# ==============================================================================
# Script: 02_stage2_parsimonious_st_eblup.R
# Purpose: Fit parsimonious multi-temporal Fay-Herriot EBLUP (REML), compute
#          analytical Prasad-Rao MSE, decadal fluxes, and export Tables 2–5.
# ==============================================================================

suppressPackageStartupMessages({
  library(sae)
  library(sf)
  library(dplyr)
  library(tidyr)
  library(readr)
})

# Resolve repository root (Carbon_flux_Shawnee/) from Scripts/
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getSourceEditorContext()$path
  if (nzchar(script_path)) setwd(dirname(dirname(script_path)))
}
if (!file.exists(file.path("Data", "FH_Model_Input_Long_Format_2003_2024.csv")) &&
    dir.exists("C:/Github_Repos/Carbon_flux_Shawnee")) {
  setwd("C:/Github_Repos/Carbon_flux_Shawnee")
}

# Relative paths matching 01_stage1_rf_validation.py (Data/ and results/)
input_csv <- file.path("Data", "FH_Model_Input_Long_Format_2003_2024.csv")
hex_shp   <- file.path("Data", "Hexagon_Domains_UTM16N.shp")
out_dir   <- "results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Complete COUNTY lookup from shapefile (eliminates NA counties in unsampled 2003 domains)
hex_lookup <- st_read(hex_shp, quiet = TRUE) %>%
  st_drop_geometry() %>%
  dplyr::select(DOMAIN_ID, COUNTY_SHP = COUNTY) %>%
  distinct(DOMAIN_ID, .keep_all = TRUE)

df_all <- as.data.frame(read_csv(input_csv, show_col_types = FALSE)) %>%
  left_join(hex_lookup, by = "DOMAIN_ID") %>%
  mutate(COUNTY = coalesce(COUNTY, COUNTY_SHP)) %>%
  dplyr::select(-COUNTY_SHP)

num_vars <- c("Direct_Carbon_Mg_Ha", "Direct_Variance_Ha", "Standard_Error_Ha",
              "H_mean", "Canopy_Cover_mean", "Elevation_mean", "Slope_mean",
              "TWI_mean", "Forest_Area_ha", "Forest_Pixels")
for (v in num_vars) {
  if (v %in% names(df_all)) df_all[[v]] <- as.numeric(df_all[[v]])
}

# 1. Parsimonious Feature Engineering & REML Fit (Table 2)
df_all$log_Slope    <- log(pmax(df_all$Slope_mean, 0) + 1.0)
df_all$EPOCH_FACTOR <- factor(df_all$EPOCH, levels = c(2003, 2009, 2019, 2024))

has_dir <- !is.na(df_all$Direct_Carbon_Mg_Ha) &
  !is.na(df_all$Direct_Variance_Ha) &
  (df_all$Direct_Variance_Ha > 0)
df_sampled <- df_all[has_dir, ]

pars_formula <- Direct_Carbon_Mg_Ha ~ H_mean + log_Slope + EPOCH_FACTOR
fh_pars <- eblupFH(formula = pars_formula, vardir = Direct_Variance_Ha,
                   method = "REML", data = df_sampled)

sigma2_u <- as.numeric(fh_pars$fit$refvar)
coef_tab <- fh_pars$fit$estcoef
beta_hat <- as.numeric(coef_tab$beta)

table2_fixed_effects <- data.frame(
  Covariate = rownames(coef_tab),
  Beta      = round(coef_tab$beta, 2),
  Std_Error = round(coef_tab$std.error, 2),
  t_value   = round(coef_tab$tvalue, 2),
  p_value   = round(coef_tab$pvalue, 3),
  row.names = NULL
)
write_csv(table2_fixed_effects, file.path(out_dir, "Table2_FH_Fixed_Effects.csv"))

cat(sprintf("\nREML between-domain variance (sigma2_u): %.2f (N = %d sampled)\n", sigma2_u, nrow(df_sampled)))
print(table2_fixed_effects)

# 2. Predictions & Analytical Prasad-Rao MSE across all 540 domain-epochs
X_all   <- model.matrix(~ H_mean + log_Slope + EPOCH_FACTOR, data = df_all)
y_syn   <- as.vector(X_all %*% beta_hat)
mse_res <- mseFH(formula = pars_formula, vardir = Direct_Variance_Ha,
                 method = "REML", data = df_sampled)

y_eblup   <- numeric(nrow(df_all))
gamma_d   <- numeric(nrow(df_all))
mse_eblup <- numeric(nrow(df_all))

y_eblup[has_dir]   <- as.vector(fh_pars$eblup)
gamma_d[has_dir]   <- sigma2_u / (sigma2_u + df_sampled$Direct_Variance_Ha)
mse_eblup[has_dir] <- as.vector(mse_res$mse)

# Unsampled domains (synthetic prediction)
y_eblup[!has_dir] <- y_syn[!has_dir]
gamma_d[!has_dir] <- 0

X_sampled <- X_all[has_dir, , drop = FALSE]
cov_beta  <- solve(t(X_sampled) %*% diag(1 / (sigma2_u + df_sampled$Direct_Variance_Ha)) %*% X_sampled)
for (i in which(!has_dir)) {
  x_i <- matrix(X_all[i, ], nrow = 1)
  mse_eblup[i] <- sigma2_u + as.numeric(x_i %*% cov_beta %*% t(x_i))
}

df_all_res <- df_all %>%
  mutate(
    EBLUP_Carbon_Mg_Ha     = round(y_eblup, 3),
    Synthetic_Carbon_Mg_Ha = round(y_syn, 3),
    Gamma_Weight           = round(gamma_d, 4),
    MSE_EBLUP              = round(mse_eblup, 4),
    RMSE_EBLUP             = round(sqrt(mse_eblup), 3),
    CV_EBLUP_Percent       = round((sqrt(mse_eblup) / y_eblup) * 100, 2),
    Total_Carbon_Mg        = round(y_eblup * Forest_Area_ha, 2),
    Total_Carbon_Tg        = round((y_eblup * Forest_Area_ha) / 1e6, 4)
  )

write_csv(df_all_res, file.path(out_dir, "FH_EBLUP_Decadal_Carbon_Estimates_Long.csv"))

# 3. Wide Table & Fluxes (bug fixed: Tg_2019 - Tg_2009; complete COUNTY via hex_lookup)
split_epochs <- split(df_all_res, df_all_res$EPOCH)

df_wide <- split_epochs[["2003"]] %>%
  dplyr::select(DOMAIN_ID, COUNTY, Forest_Area_ha_2003 = Forest_Area_ha,
                EBLUP_2003 = EBLUP_Carbon_Mg_Ha, RMSE_2003 = RMSE_EBLUP, Tg_2003 = Total_Carbon_Tg) %>%
  left_join(split_epochs[["2009"]] %>%
              dplyr::select(DOMAIN_ID, Forest_Area_ha_2009 = Forest_Area_ha,
                            EBLUP_2009 = EBLUP_Carbon_Mg_Ha, RMSE_2009 = RMSE_EBLUP, Tg_2009 = Total_Carbon_Tg),
            by = "DOMAIN_ID") %>%
  left_join(split_epochs[["2019"]] %>%
              dplyr::select(DOMAIN_ID, Forest_Area_ha_2019 = Forest_Area_ha,
                            EBLUP_2019 = EBLUP_Carbon_Mg_Ha, RMSE_2019 = RMSE_EBLUP, Tg_2019 = Total_Carbon_Tg),
            by = "DOMAIN_ID") %>%
  left_join(split_epochs[["2024"]] %>%
              dplyr::select(DOMAIN_ID, Forest_Area_ha_2024 = Forest_Area_ha,
                            EBLUP_2024 = EBLUP_Carbon_Mg_Ha, RMSE_2024 = RMSE_EBLUP, Tg_2024 = Total_Carbon_Tg),
            by = "DOMAIN_ID") %>%
  mutate(
    Flux_2003_2009_Mg_Ha       = round(EBLUP_2009 - EBLUP_2003, 3),
    Flux_2009_2019_Mg_Ha       = round(EBLUP_2019 - EBLUP_2009, 3),
    Flux_2019_2024_Mg_Ha       = round(EBLUP_2024 - EBLUP_2019, 3),
    Net_Change_2003_2024_Mg_Ha = round(EBLUP_2024 - EBLUP_2003, 3),
    Flux_2003_2009_Tg          = round(Tg_2009 - Tg_2003, 4),
    Flux_2009_2019_Tg          = round(Tg_2019 - Tg_2009, 4),
    Flux_2019_2024_Tg          = round(Tg_2024 - Tg_2019, 4),
    Net_Stock_Change_Tg        = round(Tg_2024 - Tg_2003, 4)
  )

write_csv(df_wide, file.path(out_dir, "FH_Decadal_Carbon_Flux_2003_2024_Final.csv"))

# 4. Table 3: SAE Precision Gains, CV Reduction & Shrinkage Diagnostics
df_perf <- df_all_res %>%
  filter(!is.na(Direct_Carbon_Mg_Ha) & !is.na(Direct_Variance_Ha) & Direct_Variance_Ha > 0) %>%
  mutate(
    CV_Direct_Percent    = (sqrt(Direct_Variance_Ha) / Direct_Carbon_Mg_Ha) * 100,
    VRF                  = Direct_Variance_Ha / MSE_EBLUP,
    CV_Reduction_Percent = ((CV_Direct_Percent - CV_EBLUP_Percent) / CV_Direct_Percent) * 100
  )

table3_sae_perf <- df_perf %>%
  group_by(EPOCH) %>%
  summarize(
    Sampled_n             = n(),
    Direct_Mean           = round(mean(Direct_Carbon_Mg_Ha), 2),
    EBLUP_Mean            = round(mean(EBLUP_Carbon_Mg_Ha), 2),
    Direct_CV_Pct         = round(mean(CV_Direct_Percent, na.rm = TRUE), 2),
    EBLUP_CV_Pct          = round(mean(CV_EBLUP_Percent, na.rm = TRUE), 2),
    Mean_CV_Reduction_Pct = round(mean(CV_Reduction_Percent, na.rm = TRUE), 2),
    Mean_VRF              = round(mean(VRF, na.rm = TRUE), 2),
    Max_VRF               = round(max(VRF, na.rm = TRUE), 2),
    Mean_Gamma            = round(mean(Gamma_Weight), 2),
    .groups = "drop"
  )

write_csv(table3_sae_perf, file.path(out_dir, "Table3_SAE_Precision_Diagnostics.csv"))
cat("\n--- TABLE 3: SAE PRECISION GAINS ---\n")
print(as.data.frame(table3_sae_perf))

# 5. Table 4: Regional Carbon Pool & Flux Trajectory (2003–2024)
table4_regional <- df_all_res %>%
  group_by(EPOCH) %>%
  summarize(
    Sampled_n       = sum(!is.na(Direct_Carbon_Mg_Ha) & Direct_Variance_Ha > 0),
    Mean_Density    = round(mean(EBLUP_Carbon_Mg_Ha), 2),
    Min_Density     = round(min(EBLUP_Carbon_Mg_Ha), 2),
    Max_Density     = round(max(EBLUP_Carbon_Mg_Ha), 2),
    Total_Forest_ha = round(sum(Forest_Area_ha, na.rm = TRUE), 0),
    Total_Stock_Tg  = round(sum(Total_Carbon_Tg, na.rm = TRUE), 2),
    .groups = "drop"
  ) %>%
  mutate(
    Interval_Flux_Tg = c(NA, round(diff(Total_Stock_Tg), 2)),
    Annual_Rate_TgYr = c(NA, round(diff(Total_Stock_Tg) / c(6, 10, 5), 2))
  )

write_csv(table4_regional, file.path(out_dir, "Table4_Regional_Stock_and_Flux.csv"))
cat("\n--- TABLE 4: REGIONAL STOCK & FLUX ---\n")
print(as.data.frame(table4_regional))

# 6. Table 5: County-Level Decadal Carbon Dynamics (All 11 Counties, No NAs)
table5_county <- df_wide %>%
  group_by(COUNTY) %>%
  summarize(
    Hex_Domains    = n(),
    Forest_Area_ha = round(sum(Forest_Area_ha_2024, na.rm = TRUE), 0),
    Density_2003   = round(mean(EBLUP_2003), 2),
    Stock_2003_Tg  = round(sum(Tg_2003), 2),
    Density_2009   = round(mean(EBLUP_2009), 2),
    Stock_2009_Tg  = round(sum(Tg_2009), 2),
    Density_2019   = round(mean(EBLUP_2019), 2),
    Stock_2019_Tg  = round(sum(Tg_2019), 2),
    Density_2024   = round(mean(EBLUP_2024), 2),
    Stock_2024_Tg  = round(sum(Tg_2024), 2),
    Net_Change_Tg  = round(sum(Net_Stock_Change_Tg), 2),
    Percent_Gain   = round((sum(Net_Stock_Change_Tg) / sum(Tg_2003)) * 100, 1),
    .groups = "drop"
  ) %>%
  arrange(desc(Stock_2024_Tg))

write_csv(table5_county, file.path(out_dir, "Table5_County_Level_Decadal_Dynamics.csv"))
cat("\n--- TABLE 5: COUNTY-LEVEL DYNAMICS ---\n")
print(as.data.frame(table5_county))

cat(sprintf("\n[OK] Stage 2 complete! Total domains in Table 5: %d | Tables 2–5 exported to results/\n",
            sum(table5_county$Hex_Domains)))