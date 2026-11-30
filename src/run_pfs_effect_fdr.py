"""
run_pfs_effect_fdr.py
=====================
Fit the PFS-effect models (pfs_effect_models.py) for all 125 ROI x timepoint
tests, apply one Benjamini-Hochberg FDR correction, and write:

    <OUT_TABLES>/pfs_effect_fdr.csv    one row per test: effect, SE, P, q, significance
    <OUT_FIGURES>/pfs_effect_fdr.png   effect grid with FDR significance (+ .pdf)

Run from the repository root:

    python src/run_pfs_effect_fdr.py
"""
import os

import config as C
import load_data as L
import pfs_effect_models as M
from plotting import plot_effect_grid


def main():
    print("Loading data ...")
    mtr, _ = L.load_raw()

    print("Fitting TP0 linear models (HC3) and TP1-TP4 GEE (exchangeable, robust SE) ...")
    res = M.run(mtr)

    table_path = os.path.join(C.OUT_TABLES, "pfs_effect_fdr.csv")
    res.to_csv(table_path, index=False)
    print(f"  wrote {table_path}  ({len(res)} tests; "
          f"{int(res['sig_fdr'].sum())} survive BH-FDR q<{M.FDR_Q})")

    figure_path = os.path.join(C.OUT_FIGURES, "pfs_effect_fdr.png")
    plot_effect_grid(
        res, timepoints=[0, 1, 2, 3, 4], out_png=figure_path,
        figsize=(8.5, 11), value_format="{:.2f}", text_size=7.5,
        colorbar_label="PFS effect on MTR (negative = lower in PFS)",
        title=("PFS effect on MTR across the ROI × timepoint family\n"
               "TP0: baseline linear model (HC3) · TP1–TP4: GEE (exchangeable, robust SE)\n"
               f"BH-FDR across all {len(res)} tests, q<{M.FDR_Q}: *** q<.001, ** q<.01, * q<.05"),
        divider_after_first=True)
    print(f"  wrote {figure_path} (+ .pdf)")


if __name__ == "__main__":
    main()
