"""Minimal configuration for the consolidated-data notebook bundle.
Supplies only the ROI list and the dose-column naming used by the model
modules (pfs_effect_models, adjuvant_effect_models). Data loading and
label-building are no longer needed: the single consolidated CSV already
contains CMS, the symptom labels, MTR and per-ROI dose."""

ROIS = ['Amyg_BLA_l', 'Amyg_BLA_r', 'Amyg_CM_l', 'Amyg_CM_r', 'HThal_lat_l', 'HThal_lat_r', 'HThal_med_l', 'HThal_med_r', 'LC_l', 'LC_r', 'PBN_lat_l', 'PBN_lat_r', 'PBN_med_l', 'PBN_med_r', 'RN_l', 'RN_r', 'SN_l', 'SN_r', 'Thal_DNT_l', 'Thal_DNT_r', 'Thal_SMA_l', 'Thal_SMA_r', 'VTA_l', 'VTA_r', 'vPAG']

def dose_col(roi):
    """Radiation-dose column matching an ROI (e.g. RN_l -> RD_RN_l)."""
    return "RD_" + roi

# kept only so model-module imports resolve; nothing in the notebook writes here
OUT_TABLES = "outputs/tables"
OUT_FIGURES = "outputs/figures"
