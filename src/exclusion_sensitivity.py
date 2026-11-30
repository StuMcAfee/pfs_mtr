"""Test whether voxel exclusion (<= 10 pu) biases the PFS effect estimates.

Usage (from the repository root):
    python src/exclusion_sensitivity.py <analysis_table.csv> <excluded_voxels_by_session.csv> src outputs/exclusion

1. Compares the percentage of voxels excluded at <= 10 pu between PFS and non-PFS
   participants for each ROI and timepoint (Mann-Whitney U, Benjamini-Hochberg).
2. Refits the PFS-effect models (a) with the percentage excluded as an extra
   covariate and (b) omitting sessions with more than 25% of an ROI excluded,
   and compares estimates and FDR significance with the primary models.
"""
import sys, os
import numpy as np
import pandas as pd
from scipy import stats

CONS, EXCL, SRC, OUT = sys.argv[1:5]
sys.path.insert(0, SRC)
import pfs_effect_models as M   # noqa: E402
import config as C               # noqa: E402

os.makedirs(OUT, exist_ok=True)
mtr = pd.read_csv(CONS)
ex = pd.read_csv(EXCL)
pct = ex.pivot_table(index=["MRN", "TimePoint"], columns="ROI", values="pct_low").add_prefix("EXCL_").reset_index()
mtr = mtr.merge(pct, on=["MRN", "TimePoint"], how="left", validate="one_to_one")
assert mtr.filter(like="EXCL_").notna().all().all()

# ---------------- 1. group difference in % excluded ----------------
rows = []
for roi in C.ROIS:
    for tp in range(5):
        d = mtr[mtr.TimePoint == tp]
        a, b = d.loc[d.CMS == 1, "EXCL_" + roi], d.loc[d.CMS == 0, "EXCL_" + roi]
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue if (a.sum() + b.sum()) > 0 else 1.0
        rows.append({"roi": roi, "timepoint": tp, "mean_pct_PFS": a.mean(), "mean_pct_nonPFS": b.mean(),
                     "median_pct_PFS": a.median(), "median_pct_nonPFS": b.median(), "p": p})
grp = pd.DataFrame(rows)
grp["q"] = M.benjamini_hochberg(grp.p.values)
grp.to_csv(os.path.join(OUT, "exclusion_group_comparison.csv"), index=False)


# ---------------- 2. PFS models with exclusion handled ----------------
def run_models(data, extra=None):
    """Same models as pfs_effect_models.run, optionally with an ROI-specific extra covariate."""
    out = []
    tp0 = data[data.TimePoint == 0]
    for roi in C.ROIS:
        cov = [] if extra is None or data[extra + roi].nunique() < 2 else [extra + roi]
        d = tp0.dropna(subset=[roi, "CMS", "AGE", "VOL"] + cov)
        if cov and d[cov[0]].nunique() < 2:
            cov = []
        X = np.column_stack([np.ones(len(d)), d.CMS, d.AGE, d.VOL] + [d[c] for c in cov])
        beta, se, p = M.ols_robust(d[roi].values, X)
        out.append({"roi": roi, "timepoint": 0, "effect": beta[1], "se": se[1], "p": p[1]})
    post = data[data.TimePoint.isin(M.POST_TPS)]
    for roi in C.ROIS:
        dose = C.dose_col(roi)
        cov = [] if extra is None or data[extra + roi].nunique() < 2 else [extra + roi]
        d = post.dropna(subset=[roi, "CMS", "AGE", "VOL", dose] + cov)
        tp, pfs = d.TimePoint.values, d.CMS.values.astype(float)
        cols, names = [np.ones(len(d))], ["intercept"]
        for k in M.POST_TPS[1:]:
            cols.append((tp == k).astype(float)); names.append(f"tp{k}")
        cols.append(pfs); names.append("CMS")
        for k in M.POST_TPS[1:]:
            cols.append(pfs * (tp == k)); names.append(f"CMS:tp{k}")
        cols += [d.AGE.values, d.VOL.values, d[dose].values] + [d[c].values for c in cov]
        X = np.column_stack(cols)
        beta, V, _ = M.fit_gee_robust(d[roi].values, X, d.MRN.values)
        ncl = d.MRN.nunique()
        for k in M.POST_TPS:
            L = np.zeros(X.shape[1]); L[names.index("CMS")] = 1
            if k != 1:
                L[names.index(f"CMS:tp{k}")] = 1
            est, se, p = M.contrast(beta, V, L, ncl, X.shape[1])
            out.append({"roi": roi, "timepoint": k, "effect": est, "se": se, "p": p})
    res = pd.DataFrame(out)
    res["q"] = M.benjamini_hochberg(res.p.values)
    return res.set_index(["roi", "timepoint"])


base = run_models(mtr)
check = M.run(mtr.copy()).set_index(["roi", "timepoint"])
assert np.allclose(base.effect, check.effect.reindex(base.index)), "base model mismatch"

adj = run_models(mtr, extra="EXCL_")
trim = mtr.copy()
for roi in C.ROIS:
    trim.loc[trim["EXCL_" + roi] > 25, roi] = np.nan
trimmed = run_models(trim)
n_trimmed = {roi: int((mtr["EXCL_" + roi] > 25).sum()) for roi in C.ROIS}

comp = pd.concat({"base": base, "excl_covariate": adj, "trim_gt25": trimmed}, axis=1)
comp.columns = [f"{a}_{b}" for a, b in comp.columns]
comp = comp.reset_index()
comp.to_csv(os.path.join(OUT, "pfs_effect_exclusion_sensitivity.csv"), index=False)

# ---------------- summary ----------------
sig_b = comp.base_q < 0.05
print("Group difference in % excluded (q<0.05):", int((grp.q < 0.05).sum()), "of", len(grp))
print(grp[grp.q < 0.05].round(3).to_string(index=False))
print("\nRegions with nonzero exclusion and nominal group difference (p<0.05):")
print(grp[(grp.p < 0.05)].round(3).to_string(index=False))
for name in ("excl_covariate", "trim_gt25"):
    e, q = comp[f"{name}_effect"], comp[f"{name}_q"]
    r = np.corrcoef(comp.base_effect, e)[0, 1]
    print(f"\n{name}: r(estimates) = {r:.4f}; base FDR-sig {int(sig_b.sum())}, now {int((q < 0.05).sum())}, "
          f"kept {int((sig_b & (q < 0.05)).sum())}, lost {sorted(zip(comp.roi[sig_b & (q >= 0.05)], comp.timepoint[sig_b & (q >= 0.05)]))}, "
          f"gained {sorted(zip(comp.roi[~sig_b & (q < 0.05)], comp.timepoint[~sig_b & (q < 0.05)]))}")
    ratio = (e / comp.base_effect)[sig_b]
    print(f"  among base-significant: sign kept {int(((e * comp.base_effect) > 0)[sig_b].sum())}/{int(sig_b.sum())}, "
          f"median ratio {ratio.median():.3f} (range {ratio.min():.2f} to {ratio.max():.2f})")
print("\nSessions trimmed (>25% excluded):", {k: v for k, v in n_trimmed.items() if v})
focus = comp[comp.roi.isin(["HThal_med_l", "HThal_med_r", "PBN_lat_l", "PBN_lat_r", "PBN_med_l", "PBN_med_r", "LC_l", "vPAG"])]
print("\nFocus regions (effect, q):")
print(focus[["roi", "timepoint", "base_effect", "base_q", "excl_covariate_effect", "excl_covariate_q",
             "trim_gt25_effect", "trim_gt25_q"]].round(3).to_string(index=False))
