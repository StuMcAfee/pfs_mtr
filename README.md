# MTR analysis of cerebellar efferent targets in posterior fossa syndrome

Image preprocessing, region-of-interest (ROI) extraction, and statistical analysis code
for the longitudinal magnetization transfer ratio (MTR) study of the SJMB12 cohort.

## Pipeline

| Step | File | What it does |
|---|---|---|
| 1 | `preprocessing/01_normalize_mtr_to_template.ipynb` | Registers each native-space MTR map, restricted to gray and white matter, to the MNI152 template (similarity, then SyN) and saves it on the ROI voxel grid. |
| 2 | `preprocessing/02_normalize_dose_to_template.ipynb` | Carries each planning dose map from CT space through native MTR space into template space, for regional dose covariates. |
| 3 | `roi_extraction/03_extract_roi_mtr.m` | Computes mean MTR in each ROI for every session, counts voxels excluded by the intensity thresholds (10 and 70 pu), and compares exclusion rates between groups. |
| 4 | `src/run_pfs_effect_fdr.py` | PFS effect at each ROI and timepoint: TP0 linear model (HC3) and TP1–TP4 GEE (exchangeable, robust SE), one Benjamini-Hochberg correction across 125 tests. |
| 5 | `src/run_adjuvant_effect_fdr.py` | Change from the pre-adjuvant TP0 baseline at each ROI and later timepoint (GEE), one Benjamini-Hochberg correction across 100 tests. |
| 6 | `src/exclusion_sensitivity.py` | Tests whether voxel exclusion at 10 pu differs by group and whether it biases the PFS effects (exclusion as covariate; omitting sessions with >25% excluded). Needs the session table and the exclusion counts from step 3. |
| 7 | `figures_notebook/mtr_glassdelta_auprc.ipynb` | Self-contained notebook with de-identified derived data (`SJMB12_consolidated_deid.csv`; randomized participant IDs). Reproduces the Glass's Δ trajectory figures (PFS and adjuvant-therapy effects) and the symptom-level AUPRC analysis (2,000 label permutations, stratified bootstrap CIs, Benjamini-Hochberg across 100 region-symptom pairs). |
| – | `roi_volumes.csv` | Voxel count and volume of each ROI mask (0.737 mm isotropic template grid). |

MTR synthesis and tissue segmentation were performed beforehand in SPM12 (see manuscript Methods).

### Statistics modules (`src/`)

- `pfs_effect_models.py`: model definitions for step 4, plus the shared GEE solver, robust contrasts, and Benjamini-Hochberg procedure
- `adjuvant_effect_models.py`: model definitions for step 5
- `plotting.py`: effect-grid figure shared by both run scripts
- `config.py`, `load_data.py`: paths, ROI list, and data loading. **These two are templates**; check the input path, the dose-column naming (`RD_<ROI>`), and the expected columns listed in `load_data.py` against your data.

## Requirements

- Python 3.9+ with `antspyx`, `nibabel`, `nilearn` (steps 1–2) and `numpy`, `pandas`, `scipy`, `matplotlib` (steps 4–5)
- MATLAB R2019b+ with the NIfTI and ANALYZE toolbox (`load_nii`) and, for the group
  comparison, the Statistics and Machine Learning Toolbox (step 3)

## Before running

Each file begins with a settings block (or `src/config.py` for steps 4–5). Replace the
placeholder paths, written as `<path/to/...>`, with local paths. Participant imaging data
are not included. Run steps 4–5 from the repository root, e.g. `python src/run_pfs_effect_fdr.py`;
results are written to `outputs/tables/` and `outputs/figures/`.

## Outputs of step 3

- `roi_mtr_by_session.csv`: one row per session, one column per ROI (mean MTR, pu)
- `roi_voxel_exclusion_by_session.csv`: one row per session and ROI, with voxels in the mask,
  voxels used, voxels excluded at or below 10 pu, at or above 70 pu, or missing, and percentage excluded
- `roi_voxel_exclusion_group_comparison.csv`: per ROI and timepoint, median percentage excluded
  in each group, Wilcoxon rank-sum P, and Benjamini-Hochberg q
