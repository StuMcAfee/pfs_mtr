"""
run_adjuvant_effect_fdr.py
==========================
Fit the adjuvant-therapy models (adjuvant_effect_models.py) for all 100
ROI x timepoint tests (change from the pre-adjuvant TP0 baseline), apply one
Benjamini-Hochberg FDR correction, and write:

    <OUT_TABLES>/adjuvant_effect_fdr.csv
    <OUT_FIGURES>/adjuvant_effect_fdr.png (+ .pdf)

Run from the repository root:

    python src/run_adjuvant_effect_fdr.py
"""
import os

import config as C
import load_data as L
import adjuvant_effect_models as A
from plotting import plot_effect_grid


def main():
    print("Loading data ...")
    mtr, _ = L.load_raw()

    print("Fitting GEE per ROI across TP0-TP4 (TP0 = pre-adjuvant reference) ...")
    res = A.run(mtr)

    table_path = os.path.join(C.OUT_TABLES, "adjuvant_effect_fdr.csv")
    res.to_csv(table_path, index=False)
    print(f"  wrote {table_path}  ({len(res)} tests; "
          f"{int(res['sig_fdr'].sum())} survive BH-FDR q<{A.FDR_Q})")

    figure_path = os.path.join(C.OUT_FIGURES, "adjuvant_effect_fdr.png")
    plot_effect_grid(
        res, timepoints=[1, 2, 3, 4], out_png=figure_path,
        figsize=(7.5, 11), value_format="{:+.2f}", text_size=8,
        colorbar_label="MTR change from pre-adjuvant baseline (TP0)",
        title=("Effect of adjuvant therapy on regional MTR\n"
               "GEE across TP0–TP4 (TP0 = pre-adjuvant reference), robust SE,\n"
               f"adjusted for PFS status, age, volume · BH-FDR over {len(res)} tests\n"
               "*** q<.001, ** q<.01, * q<.05"))
    print(f"  wrote {figure_path} (+ .pdf)")


if __name__ == "__main__":
    main()
