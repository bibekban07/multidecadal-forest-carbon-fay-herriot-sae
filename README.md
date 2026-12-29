# Multidecadal Forest Carbon Small Area Estimation (SAE)

Reproducible analysis code, pre-processed inputs, and figure generation scripts for:

> **Integrating Spaceborne LiDAR, Harmonized Landsat, and Multi-Temporal Fay-Herriot Small Area Estimation to Quantify Multidecadal Carbon Dynamics Across Fragmented Temperate Hardwood Forests**
>
> **Authors:** Bibek Ban, Guangxing Wang, John W. Groninger, and Jonathan W.F. Remo  
> **Affiliation:** Southern Illinois University Carbondale, Carbondale, IL, USA

---

## Overview

This repository implements a two-stage small area estimation (SAE) framework to quantify live aboveground forest carbon stocks and net multidecadal fluxes (2003–2024) across **135 hexagonal domains** (~10,000 ha each; 540 domain-epochs) spanning 11 counties in Southern Illinois, including the Greater Shawnee National Forest.

- **Stage 1 (Wall-to-Wall Canopy Height Mapping):** Sensor-pooled spaceborne LiDAR canopy height observations (ICESat-1/GLAS and ICESat-2/ATLAS) integrated with radiometrically harmonized 30-m Landsat predictors using Random Forest modeling.
- **Stage 2 (Multi-Temporal Fay-Herriot SAE):** Spatio-temporal Empirical Best Linear Unbiased Prediction (EBLUP) combining design-based USDA Forest Inventory and Analysis (FIA) direct estimates, three-tier Generalized Variance Function (GVF) smoothing, and Stage 1 remote sensing covariates with Prasad-Rao Mean Squared Error (MSE) uncertainty estimation.

---

## Repository Structure

```text
multidecadal-forest-carbon-fay-herriot-sae/
├── Data/
│   ├── FH_Model_Input_Long_Format_2003_2024.csv   # Merged domain-epoch inputs for Stage 2 FH modeling
│   ├── FIA_Hex_Carbon_Estimates_2003_2024.csv     # Design-based FIA direct carbon estimates & GVF variances
│   ├── Hexagon_Domains_UTM16N.shp (.dbf/.prj/.shx)# 135 hexagonal estimation domains (NAD83 / UTM Zone 16N)
│   └── stage1_rf_training_data_[2003-2024].csv    # Epoch-specific training datasets for Stage 1 RF models
├── Scripts/
│   ├── 00_fia_county_nested_hexagon.R             # Stage 0: FIA direct estimation & 3-tier GVF variance smoothing
│   ├── 01_Stage1_rf_validation.py                 # Stage 1: Random Forest canopy height modeling & spatial validation
│   ├── 02_stage2_parsimonious_st_eblup.R          # Stage 2: Multi-temporal Fay-Herriot EBLUP & Prasad-Rao MSE
│   └── 03_export_final_figures.R                  # Generates manuscript summary tables and publication figures
├── requirements.txt                               # Python package dependencies
├── run_all.R                                      # Master script to execute the full pipeline end-to-end
└── README.md
```

---

## Software Requirements & Installation

### 1. R Environment (Recommended: R ≥ 4.2)
Required R packages for spatial data processing, Fay-Herriot SAE modeling, and figure generation:
```r
install.packages(c("sae", "sf", "dplyr", "tidyr", "ggplot2", "patchwork", "scales", "readr"))
```

### 2. Python Environment (Recommended: Python ≥ 3.9)
Install the required Python dependencies listed in `requirements.txt`:
```bash
pip install -r requirements.txt
```

---

## How to Run

### Run the Complete Pipeline
Open R or RStudio in the root directory of this repository and run:
```r
source("run_all.R")
```
Running `run_all.R` executes Stages 0 through 3 sequentially and automatically generates the `results/` (CSV summary tables) and `figures/` (high-resolution publication figures) directories.

### Run Individual Stages
If you wish to run steps independently:
1. **FIA Direct Estimates & GVF Smoothing:** `source("Scripts/00_fia_county_nested_hexagon.R")`
2. **Stage 1 Canopy Height Modeling (Terminal):** `python Scripts/01_Stage1_rf_validation.py`
3. **Stage 2 Multi-Temporal Fay-Herriot EBLUP:** `source("Scripts/02_stage2_parsimonious_st_eblup.R")`
4. **Export Figures & Tables:** `source("Scripts/03_export_final_figures.R")`

---

## Data Availability & Privacy Note

In accordance with USDA Forest Service privacy regulations (7 U.S.C. § 2276), exact FIA plot coordinates are confidential. All domain-level FIA direct estimates and variance components provided in `Data/` were computed from publicly available, fuzz-and-swap perturbed FIA records aggregated to the 10,000-ha hexagonal grid.

---

## Citation

If you use this code or data in your research, please cite: