# ==============================================================================
# Script: 00_fia_county_nested_hexagons.R (Gap-Free Seamless Version)
# Purpose: Generate 135 seamless county-nested hexagons (no gaps/slivers) and
#          extract clean AG_LIVE carbon ground truth (2003, 2009, 2019, 2024).
# ==============================================================================

# 1. Packages
library(rFIA)
library(sf)
library(tigris)
library(dplyr)
library(readr)

# 2. Resolve repository root (Carbon_flux_Shawnee/) from Scripts/
if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  script_path <- rstudioapi::getSourceEditorContext()$path
  if (nzchar(script_path)) setwd(dirname(dirname(script_path)))
}

# Relative paths (requires raw Illinois FIADB CSVs in Data/FIA_DATA/)
fia_path          <- file.path("Data", "FIA_DATA")
script_output_dir <- file.path("Data", "fia_hexagon_outputs")
if (!dir.exists(script_output_dir)) dir.create(script_output_dir, recursive = TRUE)

# 3. Define 11 Southern Illinois Counties (Shawnee Region)
so_il_counties <- c(
  "Jackson", "Williamson", "Saline", "Gallatin",
  "Union", "Johnson", "Pope", "Hardin",
  "Alexander", "Pulaski", "Massac"
)

message("Fetching Illinois county boundaries...")
il_counties <- counties(state = "IL", cb = TRUE, resolution = "5m")

study_area <- il_counties %>%
  filter(NAME %in% so_il_counties) %>%
  select(COUNTYFP, COUNTY = NAME) %>%
  st_transform(32616) # UTM Zone 16N

# 4. Construct Seamless County-Nested Hexagonal Domains
message("Constructing base hexagonal grid...")
hex_grid <- st_make_grid(study_area, cellsize = 10745, square = FALSE)
hex_raw  <- st_sf(HEX_RAW_ID = seq_along(hex_grid), geometry = hex_grid)

message("Intersecting grid with county boundaries to enforce nested structure...")
hex_split <- st_intersection(hex_raw, study_area) %>%
  st_collection_extract("POLYGON") %>%
  mutate(
    PART_ID = row_number(),
    AREA_HA = as.numeric(st_area(geometry)) / 10000
  )

# Separate into cores (>= 1,500 ha) and slivers (< 1,500 ha)
slivers <- hex_split %>% filter(AREA_HA < 1500)
cores   <- hex_split %>% filter(AREA_HA >= 1500) %>% mutate(CORE_ID = row_number())

message("Merging boundary slivers into adjacent neighboring domains within the same county...")
if (nrow(slivers) > 0 && nrow(cores) > 0) {
  touching <- st_touches(slivers, cores)
  
  target_core_ids <- sapply(seq_along(touching), function(i) {
    nbr_indices <- touching[[i]]
    if (length(nbr_indices) == 0) return(NA_integer_)
    
    sliver_co <- slivers$COUNTY[i]
    valid_nbrs <- nbr_indices[cores$COUNTY[nbr_indices] == sliver_co]
    if (length(valid_nbrs) == 0) return(NA_integer_)
    
    best_nbr <- valid_nbrs[which.max(cores$AREA_HA[valid_nbrs])]
    cores$CORE_ID[best_nbr]
  })
  
  slivers$ASSIGNED_CORE <- target_core_ids
  
  slivers_to_merge <- slivers %>%
    filter(!is.na(ASSIGNED_CORE)) %>%
    mutate(MERGE_GROUP = ASSIGNED_CORE) %>%
    select(COUNTY, COUNTYFP, MERGE_GROUP, geometry)
  
  cores_prepared <- cores %>%
    mutate(MERGE_GROUP = CORE_ID) %>%
    select(COUNTY, COUNTYFP, MERGE_GROUP, geometry)
  
  slivers_isolated <- slivers %>%
    filter(is.na(ASSIGNED_CORE)) %>%
    mutate(MERGE_GROUP = -row_number()) %>%
    select(COUNTY, COUNTYFP, MERGE_GROUP, geometry)
  
  all_parts <- bind_rows(cores_prepared, slivers_to_merge, slivers_isolated)
  
  hex_domains <- all_parts %>%
    group_by(COUNTY, COUNTYFP, MERGE_GROUP) %>%
    summarise(geometry = st_union(st_make_valid(geometry)), .groups = "drop") %>%
    st_cast("MULTIPOLYGON") %>%
    mutate(
      DOMAIN_ID = row_number(),
      AREA_HA = as.numeric(st_area(geometry)) / 10000
    ) %>%
    select(DOMAIN_ID, COUNTY, COUNTYFP, AREA_HA)
} else {
  hex_domains <- cores %>%
    mutate(DOMAIN_ID = row_number()) %>%
    select(DOMAIN_ID, COUNTY, COUNTYFP, AREA_HA)
}

message("Total seamless domains created: ", nrow(hex_domains))

# 5. Load Local Illinois FIA Database
if (!dir.exists(fia_path)) {
  stop("Raw FIADB directory not found at: ", fia_path,
       "\nDownload Illinois FIADB CSVs from https://apps.fs.usda.gov/fia/datamart/")
}

message("Loading local FIA tables into memory...")
required_fia_tables <- c(
  "PLOT", "COND", "TREE",
  "POP_ESTN_UNIT", "POP_EVAL", "POP_STRATUM",
  "POP_EVAL_TYP", "POP_EVAL_GRP",
  "POP_PLOT_STRATUM_ASSGN", "PLOTGEOM"
)

il_fia <- readFIA(dir = fia_path, tables = required_fia_tables, states = "IL")

# 6. Extract Aboveground Carbon (AG_LIVE) using byPool = TRUE
hex_domains_fia_crs <- st_transform(hex_domains, 4269)

message("Extracting domain-level carbon pools across inventory years...")
hex_carbon_raw <- carbon(
  db = il_fia,
  polys = hex_domains_fia_crs,
  returnSpatial = TRUE,
  byPool = TRUE
)

target_epochs <- c(2003, 2009, 2019, 2024)

candidate_plot_cols <- c("nPlots_AREA", "nPlots_TREE", "nPlots_COND", "nPlots", "NPLOTS")
detected_plot_col <- intersect(candidate_plot_cols, names(hex_carbon_raw))[1]
if (is.na(detected_plot_col)) {
  regex_matches <- grep("nplot", names(hex_carbon_raw), ignore.case = TRUE, value = TRUE)
  detected_plot_col <- if (length(regex_matches) > 0) regex_matches[1] else NULL
}

conv_acre_to_ha <- 2.4710538

hex_carbon_filtered <- hex_carbon_raw %>%
  filter(YEAR %in% target_epochs, POOL == "AG_LIVE") %>%
  mutate(
    AGC_Mg_Acre = CARB_ACRE,
    Percent_SE = CARB_ACRE_SE,
    Raw_SE = (Percent_SE / 100) * AGC_Mg_Acre,
    Raw_Variance = Raw_SE^2,
    Plot_Count = if (!is.null(detected_plot_col)) .data[[detected_plot_col]] else 1
  )

# 7. Apply Generalized Variance Function (GVF) for Single-Plot (n = 1) Domains
county_variance_prior <- hex_carbon_filtered %>%
  st_drop_geometry() %>%
  filter(Plot_Count >= 2, Raw_Variance > 0, !is.na(Raw_Variance)) %>%
  group_by(COUNTY, YEAR) %>%
  summarize(County_Prior = median(Raw_Variance, na.rm = TRUE), .groups = "drop")

regional_priors <- hex_carbon_filtered %>%
  st_drop_geometry() %>%
  filter(Plot_Count >= 2, Raw_Variance > 0, !is.na(Raw_Variance)) %>%
  group_by(YEAR) %>%
  summarize(Regional_Prior = median(Raw_Variance, na.rm = TRUE), .groups = "drop")

global_backup_variance <- median(
  hex_carbon_filtered$Raw_Variance[hex_carbon_filtered$Raw_Variance > 0],
  na.rm = TRUE
)
if (is.na(global_backup_variance) || global_backup_variance == 0) global_backup_variance <- 5.0

hex_carbon_clean <- hex_carbon_filtered %>%
  left_join(county_variance_prior, by = c("COUNTY", "YEAR")) %>%
  left_join(regional_priors, by = "YEAR") %>%
  mutate(
    Prior_Variance = case_when(
      !is.na(County_Prior) & County_Prior > 0 ~ County_Prior,
      !is.na(Regional_Prior) & Regional_Prior > 0 ~ Regional_Prior,
      TRUE ~ global_backup_variance
    ),
    Direct_Variance_Acre = case_when(
      Plot_Count == 0 ~ NA_real_,
      Plot_Count == 1 | is.na(Raw_Variance) | Raw_Variance == 0 ~ Prior_Variance / Plot_Count,
      TRUE ~ Raw_Variance
    ),
    Standard_Error_Acre = sqrt(Direct_Variance_Acre),
    Direct_Carbon_Mg_Ha = AGC_Mg_Acre * conv_acre_to_ha,
    Standard_Error_Ha   = Standard_Error_Acre * conv_acre_to_ha,
    Direct_Variance_Ha  = Direct_Variance_Acre * (conv_acre_to_ha^2)
  ) %>%
  select(
    DOMAIN_ID, COUNTY, AREA_HA,
    Epoch = YEAR,
    Carbon_Pool = POOL,
    Direct_Carbon_Mg_Acre = AGC_Mg_Acre,
    Standard_Error_Acre,
    Direct_Variance_Acre,
    Direct_Carbon_Mg_Ha,
    Standard_Error_Ha,
    Direct_Variance_Ha,
    Plot_Count
  ) %>%
  st_transform(32616)

# 8. Export Clean Datasets
output_gpkg <- file.path(script_output_dir, "FIA_CountyNested_Direct_Carbon_2003_2024.gpkg")
output_shp  <- file.path(script_output_dir, "Hexagon_Domains_UTM16N.shp")
output_csv  <- file.path(script_output_dir, "FIA_Hex_Carbon_Estimates_2003_2024.csv")

st_write(hex_carbon_clean, output_gpkg, delete_dsn = TRUE)
st_write(hex_domains, output_shp, append = FALSE)
write_csv(st_drop_geometry(hex_carbon_clean), output_csv)

message("Processing complete! Files generated:")
message("1. ", output_gpkg)
message("2. ", output_shp)
message("3. ", output_csv)

plot(st_geometry(hex_domains), col = "lightblue", border = "gray20",
     main = "Seamless County-Nested Domains (No Gaps)")
plot(st_geometry(study_area), border = "red", lwd = 2, add = TRUE)