"""
load_data.py
============
Load the session-level analysis table.

TEMPLATE: the original load_data.py was not included in this package. This
version reads one merged CSV; replace it if the data are assembled differently.

Required columns (one row per imaging session)
----------------------------------------------
MRN        participant identifier
TimePoint  0-4
CMS        PFS diagnosis (1 = PFS, 0 = no PFS)
AGE        age at the session
VOL        ventricular (CSF) volume at the session
<ROI>      mean MTR (pu) for each ROI in config.ROIS (from 03_extract_roi_mtr.m)
RD_<ROI>   mean radiation dose (Gy) in each ROI (see config.dose_col)
"""
import pandas as pd

import config as C

REQUIRED = ["MRN", "TimePoint", "CMS", "AGE", "VOL"]


def load_raw():
    """Return (mtr, clin): the session table and a one-row-per-participant table."""
    mtr = pd.read_csv(C.ANALYSIS_TABLE)
    missing = [c for c in REQUIRED + C.ROIS if c not in mtr.columns]
    if missing:
        raise ValueError(f"Analysis table is missing columns: {missing}")
    clin = mtr.drop_duplicates("MRN")[["MRN", "CMS"]].reset_index(drop=True)
    return mtr, clin
