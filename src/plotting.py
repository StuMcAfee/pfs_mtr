"""
plotting.py
===========
Shared helper for the ROI x timepoint effect grids written by the run_*.py
scripts: a diverging heatmap of effect estimates, annotated with each value
and its FDR significance stars.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Row order: dentato-rubro-thalamic, locus coeruleus, dopaminergic, limbic/autonomic
ROI_ORDER = ["RN_l", "RN_r", "Thal_DNT_l", "Thal_DNT_r", "Thal_SMA_l", "Thal_SMA_r",
             "LC_l", "LC_r", "SN_l", "SN_r", "VTA_l", "VTA_r",
             "PBN_lat_l", "PBN_lat_r", "PBN_med_l", "PBN_med_r",
             "Amyg_BLA_l", "Amyg_BLA_r", "Amyg_CM_l", "Amyg_CM_r",
             "HThal_lat_l", "HThal_lat_r", "HThal_med_l", "HThal_med_r", "vPAG"]


def display_name(roi):
    """'RN_l' -> 'RN-L', 'RN_r' -> 'RN-R'; other names unchanged."""
    if roi.endswith("_l"):
        return roi[:-2] + "-L"
    if roi.endswith("_r"):
        return roi[:-2] + "-R"
    return roi


def significance_stars(q):
    """*** q < .001, ** q < .01, * q < .05, otherwise empty (also for NaN)."""
    if np.isnan(q):
        return ""
    return "***" if q < 0.001 else "**" if q < 0.01 else "*" if q < 0.05 else ""


def plot_effect_grid(res, timepoints, out_png, *, figsize, value_format, text_size,
                     colorbar_label, title, divider_after_first=False):
    """Draw the effect grid from a results table and save it as PNG and PDF.

    res        DataFrame with columns roi, timepoint, effect, q_fdr
    timepoints list of timepoints to show as columns
    value_format  format for printed values, e.g. "{:.2f}" or "{:+.2f}"
    divider_after_first  draw a dashed line after the first column
                         (separates the TP0 cross-sectional model from the GEE)
    """
    effect = res.pivot(index="roi", columns="timepoint", values="effect").reindex(ROI_ORDER)
    q = res.pivot(index="roi", columns="timepoint", values="q_fdr").reindex(ROI_ORDER)

    fig, ax = plt.subplots(figsize=figsize)
    vmax = float(np.nanmax(np.abs(effect.values)))
    image = ax.imshow(effect.values, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(timepoints)))
    ax.set_xticklabels([f"TP{t}" for t in timepoints], fontsize=11)
    ax.set_yticks(range(len(ROI_ORDER)))
    ax.set_yticklabels([display_name(r) for r in ROI_ORDER], fontsize=10)

    for i, roi in enumerate(ROI_ORDER):
        for j, t in enumerate(timepoints):
            e, qq = effect.loc[roi, t], q.loc[roi, t]
            if np.isnan(e):
                continue
            stars = significance_stars(qq)
            label = value_format.format(e) + (f"\n{stars}" if stars else "")
            ax.text(j, i, label, ha="center", va="center", fontsize=text_size,
                    fontweight="bold" if stars else "normal",
                    color="white" if abs(e) / vmax > 0.55 else "black")

    colorbar = fig.colorbar(image, ax=ax, shrink=0.6)
    colorbar.set_label(colorbar_label, fontsize=10)
    if divider_after_first:
        ax.axvline(0.5, color="0.25", lw=2, ls="--")
    ax.set_title(title, fontsize=11, fontweight="bold")

    # thin white lines between cells
    ax.set_xticks(np.arange(-.5, len(timepoints), 1), minor=True)
    ax.set_yticks(np.arange(-.5, len(ROI_ORDER), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0)
    ax.tick_params(which="minor", length=0)

    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    fig.savefig(out_png.replace(".png", ".pdf"))
    plt.close(fig)
