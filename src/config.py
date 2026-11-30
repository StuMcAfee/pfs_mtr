"""
config.py
=========
Paths, ROI list, and column-name conventions shared by the analysis scripts.

TEMPLATE: the original config.py was not included in this package. Check the
paths and the dose-column naming against the analysis data before running.
"""
import os

# ---- input ----
ANALYSIS_TABLE = "<path/to/analysis_table.csv>"   # one row per imaging session (see load_data.py)

# ---- outputs ----
OUT_DIR = "outputs"
OUT_TABLES = os.path.join(OUT_DIR, "tables")
OUT_FIGURES = os.path.join(OUT_DIR, "figures")
os.makedirs(OUT_TABLES, exist_ok=True)
os.makedirs(OUT_FIGURES, exist_ok=True)

# ---- regions of interest (column names of mean MTR, pu) ----
ROIS = ["Amyg_BLA_l", "Amyg_BLA_r", "Amyg_CM_l", "Amyg_CM_r",
        "HThal_lat_l", "HThal_lat_r", "HThal_med_l", "HThal_med_r",
        "LC_l", "LC_r", "PBN_lat_l", "PBN_lat_r", "PBN_med_l", "PBN_med_r",
        "RN_l", "RN_r", "SN_l", "SN_r", "Thal_DNT_l", "Thal_DNT_r",
        "Thal_SMA_l", "Thal_SMA_r", "VTA_l", "VTA_r", "vPAG"]


def dose_col(roi):
    """Name of the column holding mean radiation dose (Gy) within an ROI."""
    return f"RD_{roi}"
