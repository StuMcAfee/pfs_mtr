"""
adjuvant_effect_models.py
=========================
Change in regional MTR during the adjuvant-therapy period, tested across the
ROI x post-adjuvant timepoint family (25 ROIs x 4 timepoints = 100 tests) with
a single Benjamini-Hochberg FDR correction at q = 0.05.

Estimand
--------
TP0 is after surgery but before adjuvant therapy, so the change from TP0 to
each later timepoint reflects the adjuvant-therapy period. One GEE per ROI is
fitted across TP0-TP4 (Gaussian family, identity link, exchangeable working
correlation within participant, robust sandwich standard errors):

    MTR ~ timepoint + PFS + age + ventricular volume        (TP0 = reference)

The coefficient for timepoint k is the mean change in MTR from TP0 at TP_k;
negative values mean MTR has fallen since TP0.

Modeling choices
----------------
* PFS status is a covariate, without a PFS x timepoint interaction, so each
  timepoint has one average change estimate net of the group difference. The
  PFS-specific effect is analyzed separately in pfs_effect_models.py.
* Radiation dose is not a covariate: dose is part of the exposure being
  measured, so adjusting for it would remove part of the effect of interest.

Interpretive limit
------------------
There is no untreated comparison group, so the change from TP0 includes
adjuvant therapy and any natural post-surgical evolution (recovery,
maturation) over the same period. It estimates the change during the
therapy period, not a causally isolated effect of radiation or chemotherapy.
"""
import numpy as np
import pandas as pd

import config as C
from pfs_effect_models import fit_gee_robust, contrast, benjamini_hochberg

ALL_TPS = [0, 1, 2, 3, 4]
POST_TPS = [1, 2, 3, 4]
FDR_Q = 0.05


def adjuvant_tests(mtr):
    """Change from TP0 at each later timepoint, for each ROI. Returns a list of dicts."""
    rows = []
    for roi in C.ROIS:
        d = mtr[mtr.TimePoint.isin(ALL_TPS)].dropna(subset=[roi, "CMS", "AGE", "VOL"])
        if d["TimePoint"].nunique() < 2:
            continue
        tp = d["TimePoint"].values

        # design columns: intercept, TP1-4 indicators (TP0 reference), PFS, age, volume
        cols, names = [np.ones(len(d))], ["intercept"]
        for k in POST_TPS:
            cols.append((tp == k).astype(float)); names.append(f"tp{k}")
        cols += [d["CMS"].values.astype(float), d["AGE"].values, d["VOL"].values]
        names += ["CMS", "AGE", "VOL"]
        X = np.column_stack(cols)

        beta, V, alpha = fit_gee_robust(d[roi].values, X, d["MRN"].values)
        n_clusters = d["MRN"].nunique()
        for k in POST_TPS:
            L = np.zeros(len(names))
            L[names.index(f"tp{k}")] = 1.0
            est, se, p = contrast(beta, V, L, n_clusters, X.shape[1])
            rows.append({"roi": roi, "timepoint": k, "effect": est, "se": se, "p": p,
                         "alpha": alpha, "n_scans": int((d["TimePoint"] == k).sum()),
                         "n_patients": n_clusters})
    return rows


def run(mtr):
    """Fit all 100 tests and apply one BH-FDR correction. Returns a DataFrame."""
    res = pd.DataFrame(adjuvant_tests(mtr))
    res["q_fdr"] = benjamini_hochberg(res["p"].values)
    res["sig_fdr"] = res["q_fdr"] < FDR_Q
    res["direction"] = np.where(res["effect"] < 0, "MTR decrease", "MTR increase")
    return res.sort_values(["roi", "timepoint"]).reset_index(drop=True)
