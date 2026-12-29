# Carbon_flux_Shawnee

Reproducible analysis code and outputs for:
> **Integrating Spaceborne LiDAR, Harmonized Landsat, and Multi-Temporal Fay-Herriot Small Area Estimation to Quantify Multidecadal Carbon Dynamics Across Fragmented Temperate Hardwood Forests**  
> Bibek Ban, Guangxing Wang, John W. Groninger and Jonathan W.F. Remo (Southern Illinois University Carbondale)

## Structure
- `data/`: Pre-processed input tables and `Hexagon_Domains_UTM16N.shp`
- `scripts/`: `00_fia_county_nested_hexagons.R`, `01_stage1_rf_validation.py`, `02_stage2_parsimonious_st_eblup.R`, `03_export_final_oup_figures.R`
- `results/`: Generated Tables 1-5 CSVs
- `figures/`: Generated OUP *Forestry* figures (PDF, SVG, 600 DPI PNG)

## How to Run
```r
source('run_all.R')
```
