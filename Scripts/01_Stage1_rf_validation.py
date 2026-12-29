# ==============================================================================
# Script: 01_stage1_rf_validation.py
# Purpose: Stage 1 Random Forest canopy height validation (In-Bag, OOB,
#          Random 5-Fold CV, and 5-Fold Spatial Block CV by DOMAIN_ID).
#          Applies overstory canopy height filter (8 <= h_canopy <= 50 m).
# ==============================================================================

from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold, GroupKFold
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error

# Resolves to C:\Github_Repos\Carbon_flux_Shawnee\
REPO_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_DIR / "Data"
OUT_DIR = REPO_DIR / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)

FEATURE_NAMES = [
    "BLUE", "GREEN", "RED", "NIR", "SWIR1", "SWIR2",
    "NDVI", "NDII", "EVI",
    "Elevation", "Slope", "Northness", "Eastness",
    "Canopy_Cover", "TWI"
]
TARGET_COL = "h_canopy"
DOMAIN_COL = "DOMAIN_ID"

RF_PARAMS = {
    "n_estimators": 400,
    "max_depth": 14,
    "min_samples_split": 10,
    "min_samples_leaf": 5,
    "max_features": "sqrt",
    "random_state": 42,
    "n_jobs": -1,
}

def eval_metrics(y_true, y_pred):
    rmse = np.sqrt(mean_squared_error(y_true, y_pred))
    return (
        round(r2_score(y_true, y_pred), 3),
        round(rmse, 2),
        round((rmse / np.mean(y_true)) * 100.0, 1),
        round(mean_absolute_error(y_true, y_pred), 2),
        round(float(np.mean(y_pred - y_true)), 3),
    )

def run_validation(label, df):
    X = df[FEATURE_NAMES].values
    y = df[TARGET_COL].values
    groups = df[DOMAIN_COL].values

    rf_full = RandomForestRegressor(**RF_PARAMS, oob_score=True).fit(X, y)
    in_r2, in_rmse, in_rrmse, in_mae, in_bias = eval_metrics(y, rf_full.predict(X))

    # Random 5-fold CV
    kf = KFold(n_splits=5, shuffle=True, random_state=42)
    rand_preds = np.zeros(len(y))
    for tr, va in kf.split(X):
        rand_preds[va] = RandomForestRegressor(**RF_PARAMS).fit(X[tr], y[tr]).predict(X[va])
    r_r2, r_rmse, r_rrmse, r_mae, r_bias = eval_metrics(y, rand_preds)

    # Spatial Block 5-fold CV
    n_splits = min(5, len(np.unique(groups)))
    gkf = GroupKFold(n_splits=n_splits)
    spat_preds = np.zeros(len(y))
    for tr, va in gkf.split(X, y, groups):
        spat_preds[va] = RandomForestRegressor(**RF_PARAMS).fit(X[tr], y[tr]).predict(X[va])
    s_r2, s_rmse, s_rrmse, s_mae, s_bias = eval_metrics(y, spat_preds)

    return {
        "Model_Setup": label,
        "N_Points": len(df),
        "Domains": int(len(np.unique(groups))),
        "Mean_H_m": round(float(np.mean(y)), 2),
        "OOB_R2": round(rf_full.oob_score_, 3),
        "Rand_R2": r_r2, "Rand_RMSE_m": r_rmse, "Rand_rRMSE_pct": r_rrmse,
        "Rand_MAE_m": r_mae, "Rand_Bias_m": r_bias,
        "Spat_R2": s_r2, "Spat_RMSE_m": s_rmse, "Spat_rRMSE_pct": s_rrmse,
        "Spat_MAE_m": s_mae, "Spat_Bias_m": s_bias,
    }

def main():
    epoch_dfs = {}
    rows = []

    for ep in ["2003", "2009", "2019", "2024"]:
        path = DATA_DIR / f"stage1_rf_training_data_{ep}.csv"
        if path.exists():
            df = pd.read_csv(path)
            # Filter to overstory canopy heights matching manuscript methodology (8 <= RH98 <= 50 m)
            df = df[(df[TARGET_COL] >= 8.0) & (df[TARGET_COL] <= 50.0)].copy()
            epoch_dfs[ep] = df
            rows.append(run_validation(f"{ep} (Single Year)", df))

    # Sensor-family pooled models
    if "2003" in epoch_dfs and "2009" in epoch_dfs:
        glas = pd.concat([epoch_dfs["2003"], epoch_dfs["2009"]], ignore_index=True)
        rows.append(run_validation("ICESat-1 GLAS Pooled (2003+2009)", glas))
    if "2019" in epoch_dfs and "2024" in epoch_dfs:
        atlas = pd.concat([epoch_dfs["2019"], epoch_dfs["2024"]], ignore_index=True)
        rows.append(run_validation("ICESat-2 ATLAS Pooled (2019+2024)", atlas))

    res_df = pd.DataFrame(rows)
    out_csv = OUT_DIR / "TableS1_Stage1_RF_Validation_Metrics.csv"
    res_df.to_csv(out_csv, index=False)
    print(res_df.to_string(index=False))
    print(f"\n[OK] Saved: {out_csv}")

if __name__ == "__main__":
    main()
