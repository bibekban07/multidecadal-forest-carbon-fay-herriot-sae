# ==============================================================================
# Script: run_all.R
# Purpose: Master pipeline runner for Carbon_flux_Shawnee
# ==============================================================================

# Resolve repository root if running inside RStudio
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getSourceEditorContext()$path
  if (nzchar(script_path)) setwd(dirname(script_path))
}

RUN_RAW_FIA <- FALSE  # Set TRUE only if raw IL FIADB CSVs are in Data/FIA_DATA/

# Use local PyCharm venv if present; otherwise fall back to system Python
PYTHON_BIN <- if (file.exists("Scripts/venv/Scripts/python.exe")) {
  normalizePath("Scripts/venv/Scripts/python.exe", mustWork = TRUE)
} else if (nzchar(Sys.which("python3"))) {
  "python3"
} else {
  "python"
}

message("=== Starting Carbon_flux_Shawnee Reproducibility Pipeline ===")

# Step 0 (Optional): Build 135 county-nested hexagons & extract FIA AG_LIVE
if (RUN_RAW_FIA) {
  message("\n[Step 0/3] Running 00_fia_county_nested_hexagon.R ...")
  source("Scripts/00_fia_county_nested_hexagon.R")
} else {
  message("\n[Step 0/3] Skipped raw FIA extraction (using pre-processed Data/ files).")
}

# Step 1: Stage 1 Random Forest Spatial Block CV (Python)
message("\n[Step 1/3] Running 01_Stage1_rf_validation.py ...")
status <- system2(PYTHON_BIN, args = "Scripts/01_Stage1_rf_validation.py")
if (status != 0) stop("Stage 1 Python script failed with exit status: ", status)

# Step 2: Stage 2 Multi-Temporal Fay-Herriot EBLUP (R)
message("\n[Step 2/3] Running 02_stage2_parsimonious_st_eblup.R ...")
source("Scripts/02_stage2_parsimonious_st_eblup.R")

# Step 3: Export OUP Forestry Publication Figures (R)
message("\n[Step 3/3] Running 03_export_final_figures.R ...")
source("Scripts/03_export_final_figures.R")

message("\n=== Pipeline Complete! Check results/ and results/figures/ ===")