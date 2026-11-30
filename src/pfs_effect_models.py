"""
pfs_effect_models.py
====================
Effect of posterior fossa syndrome (PFS) on regional MTR, tested across the
full ROI x timepoint family (25 ROIs x 5 timepoints = 125 tests) with a single
Benjamini-Hochberg false discovery rate (FDR) correction at q = 0.05.

Models
------
TP0 (25 tests): cross-sectional linear model, one per ROI, with HC3
heteroskedasticity-robust standard errors

    MTR ~ PFS + age + ventricular volume

Radiation dose is not included because no radiation had been delivered at TP0.

TP1-TP4 (100 tests): generalized estimating equations (GEE), one per ROI,
Gaussian family, identity link, exchangeable working correlation within
participant, robust (sandwich) standard errors

    MTR ~ timepoint + PFS + PFS:timepoint + age + ventricular volume + ROI dose

TP1 is the reference level, so the PFS effect at timepoint k is the linear
contrast beta_PFS + beta_PFS:TPk (beta_PFS alone at TP1). Each reported
longitudinal effect is therefore the PFS vs non-PFS difference at that
timepoint, not a test of trajectory differences.

All 125 tests estimate the same quantity (the adjusted PFS-associated MTR
difference in one ROI at one timepoint, in pu), so their P values are pooled
into one FDR family. Negative effects mean lower MTR in PFS.

Column names expected in the data (see load_data.py)
-----------------------------------------------------
MRN        participant identifier (GEE cluster)
TimePoint  0-4
CMS        PFS diagnosis (1 = PFS, 0 = no PFS)
AGE        age
VOL        ventricular (CSF) volume for that session
<ROI>      mean MTR for each ROI listed in config.ROIS
<dose>     ROI radiation dose, column name given by config.dose_col(roi)
"""
import numpy as np
import pandas as pd
from scipy import stats

import config as C

POST_TPS = [1, 2, 3, 4]
FDR_Q = 0.05


# ---------------------------------------------------------------------------
# Cross-sectional model: ordinary least squares with HC3 robust covariance
# ---------------------------------------------------------------------------
def ols_robust(y, X):
    """Fit OLS and return (beta, se, p) using HC3 robust standard errors.

    HC3 rescales each residual by 1 / (1 - leverage), which keeps standard
    errors reliable when a few observations have high influence. P values are
    two-sided, from a t distribution with n - k degrees of freedom.
    """
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta

    leverage = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
    scaled_resid = resid / (1.0 - np.clip(leverage, 0, 0.9999))
    meat = (X * (scaled_resid ** 2)[:, None]).T @ X
    V = XtX_inv @ meat @ XtX_inv

    se = np.sqrt(np.diag(V))
    t = beta / se
    p = 2 * stats.t.sf(np.abs(t), df=max(n - k, 1))
    return beta, se, p


# ---------------------------------------------------------------------------
# Longitudinal model: GEE with exchangeable correlation and sandwich covariance
# ---------------------------------------------------------------------------
def fit_gee_robust(y, X, groups, max_iter=100, tol=1e-9):
    """Fit a Gaussian/identity GEE with exchangeable working correlation.

    Iterates between (1) a moment estimate of the within-participant
    correlation alpha from Pearson residuals and (2) a generalized least
    squares update of beta, until beta stops changing. The exchangeable
    correlation matrix has a closed-form inverse, so participants with
    different numbers of sessions are handled exactly without inverting
    per-participant matrices.

    Returns
    -------
    beta : coefficient vector
    V    : robust (sandwich) covariance of beta. The dispersion parameter
           cancels in the sandwich and is not needed.
    alpha: estimated exchangeable correlation
    """
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    n, p = X.shape

    # row indices belonging to each participant
    clusters = {}
    for i, g in enumerate(groups):
        clusters.setdefault(g, []).append(i)
    clusters = {g: np.array(rows) for g, rows in clusters.items()}
    max_size = max(len(rows) for rows in clusters.values())

    beta = np.linalg.lstsq(X, y, rcond=None)[0]   # OLS starting values
    alpha = 0.0
    for _ in range(max_iter):
        # (1) exchangeable correlation from standardized residuals
        resid = y - X @ beta
        phi = (resid @ resid) / max(n - p, 1)
        std_resid = resid / np.sqrt(phi)
        cross_sum, n_pairs = 0.0, 0
        for rows in clusters.values():
            r = std_resid[rows]
            m = len(r)
            if m > 1:
                total = r.sum()
                cross_sum += (total * total - (r * r).sum()) / 2.0   # sum over pairs i<j of r_i r_j
                n_pairs += m * (m - 1) // 2
        alpha = cross_sum / (n_pairs - p) if n_pairs > p else 0.0
        if max_size > 1:
            alpha = float(np.clip(alpha, -1.0 / (max_size - 1) + 1e-4, 0.95))
        else:
            alpha = 0.0   # no participant has repeated sessions

        # (2) GLS update; inverse exchangeable matrix = (I - c J) / (1 - alpha)
        XtVX = np.zeros((p, p))
        XtVy = np.zeros(p)
        for rows in clusters.values():
            Xi, yi, m = X[rows], y[rows], len(rows)
            c = alpha / (1.0 + (m - 1) * alpha)
            col_sums = Xi.sum(axis=0)
            XtVX += (Xi.T @ Xi - c * np.outer(col_sums, col_sums)) / (1.0 - alpha)
            XtVy += (Xi.T @ yi - c * col_sums * yi.sum()) / (1.0 - alpha)
        beta_new = np.linalg.solve(XtVX, XtVy)
        converged = np.max(np.abs(beta_new - beta)) < tol
        beta = beta_new
        if converged:
            break

    # robust sandwich covariance: bread^-1 @ meat @ bread^-1
    bread = np.zeros((p, p))
    meat = np.zeros((p, p))
    for rows in clusters.values():
        Xi, yi, m = X[rows], y[rows], len(rows)
        ei = yi - Xi @ beta
        c = alpha / (1.0 + (m - 1) * alpha)
        Vinv_X = (Xi - c * np.tile(Xi.sum(axis=0), (m, 1))) / (1.0 - alpha)
        Vinv_e = (ei - c * ei.sum()) / (1.0 - alpha)
        bread += Xi.T @ Vinv_X
        score = Xi.T @ Vinv_e
        meat += np.outer(score, score)
    bread_inv = np.linalg.pinv(bread)
    V = bread_inv @ meat @ bread_inv
    return beta, V, alpha


def contrast(beta, V, L, n_clusters, n_params):
    """Estimate L @ beta with its robust SE.

    The two-sided P value uses a t distribution with
    (number of participants - number of parameters) degrees of freedom,
    a small-sample adjustment for cluster-robust inference.
    """
    est = float(L @ beta)
    se = float(np.sqrt(L @ V @ L))
    t = est / se
    p = 2 * stats.t.sf(abs(t), df=max(n_clusters - n_params, 1))
    return est, se, p


# ---------------------------------------------------------------------------
# Multiple-comparison correction
# ---------------------------------------------------------------------------
def benjamini_hochberg(pvals):
    """Benjamini-Hochberg step-up procedure; returns q values in input order."""
    p = np.asarray(pvals, float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order] * m / (np.arange(m) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1].clip(max=1.0)
    q = np.empty(m)
    q[order] = ranked
    return q


# ---------------------------------------------------------------------------
# Model drivers
# ---------------------------------------------------------------------------
def baseline_tests(mtr):
    """PFS effect at TP0 for each ROI (OLS with HC3). Returns a list of dicts."""
    rows = []
    tp0 = mtr[mtr.TimePoint == 0]
    for roi in C.ROIS:
        d = tp0.dropna(subset=[roi, "CMS", "AGE", "VOL"])
        if len(d) < 10 or d["CMS"].nunique() < 2:
            continue
        X = np.column_stack([np.ones(len(d)), d["CMS"].values,
                             d["AGE"].values, d["VOL"].values])
        beta, se, p = ols_robust(d[roi].values, X)
        rows.append({"roi": roi, "timepoint": 0, "model": "baseline_OLS_HC3",
                     "effect": beta[1], "se": se[1], "p": p[1], "n": len(d)})
    return rows


def gee_tests(mtr):
    """PFS effect at TP1-TP4 for each ROI (GEE with PFS x timepoint). Returns a list of dicts."""
    rows = []
    post = mtr[mtr.TimePoint.isin(POST_TPS)]
    for roi in C.ROIS:
        dose = C.dose_col(roi)
        d = post.dropna(subset=[roi, "CMS", "AGE", "VOL", dose])
        if d["CMS"].nunique() < 2:
            continue
        tp = d["TimePoint"].values
        pfs = d["CMS"].values.astype(float)

        # design columns: intercept, TP2-4 indicators, PFS, PFS x TP2-4, age, volume, dose
        cols, names = [np.ones(len(d))], ["intercept"]
        for k in POST_TPS[1:]:
            cols.append((tp == k).astype(float)); names.append(f"tp{k}")
        cols.append(pfs); names.append("CMS")
        for k in POST_TPS[1:]:
            cols.append(pfs * (tp == k)); names.append(f"CMS:tp{k}")
        cols += [d["AGE"].values, d["VOL"].values, d[dose].values]
        names += ["AGE", "VOL", "RD"]
        X = np.column_stack(cols)

        beta, V, alpha = fit_gee_robust(d[roi].values, X, d["MRN"].values)
        n_clusters = d["MRN"].nunique()
        i_pfs = names.index("CMS")
        for k in POST_TPS:
            L = np.zeros(len(names))
            L[i_pfs] = 1.0
            if k != POST_TPS[0]:
                L[names.index(f"CMS:tp{k}")] = 1.0
            est, se, p = contrast(beta, V, L, n_clusters, X.shape[1])
            rows.append({"roi": roi, "timepoint": k, "model": "GEE_exch_robust",
                         "effect": est, "se": se, "p": p,
                         "n": int((d["TimePoint"] == k).sum()), "alpha": alpha})
    return rows


def run(mtr):
    """Fit all 125 tests and apply one BH-FDR correction. Returns a DataFrame."""
    res = pd.DataFrame(baseline_tests(mtr) + gee_tests(mtr))
    res["q_fdr"] = benjamini_hochberg(res["p"].values)
    res["sig_fdr"] = res["q_fdr"] < FDR_Q
    res["direction"] = np.where(res["effect"] < 0, "lower in PFS", "higher in PFS")
    return res.sort_values(["roi", "timepoint"]).reset_index(drop=True)
