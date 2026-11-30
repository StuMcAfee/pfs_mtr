%% 03_extract_roi_mtr.m
% Extract mean magnetization transfer ratio (MTR) within each region of
% interest (ROI) for every imaging session, and count how many ROI voxels
% were excluded by the intensity thresholds.
%
% PURPOSE
%   For each session and each ROI, the mean MTR is taken over voxels whose
%   value lies strictly between LOWER_THRESHOLD and UPPER_THRESHOLD:
%     - values <= LOWER_THRESHOLD (10 pu) are treated as cerebrospinal fluid,
%       missing tissue, or minor normalization error;
%     - values >= UPPER_THRESHOLD (70 pu) are treated as hyperintense artifact.
%   The script also records, for every session and ROI, how many voxels fell
%   into each excluded category, so that exclusion rates can be compared
%   between groups (final section).
%
% REQUIREMENTS
%   - MATLAB R2019b or later
%   - NIfTI and ANALYZE toolbox (load_nii), e.g.
%     https://www.mathworks.com/matlabcentral/fileexchange/8797
%   - Statistics and Machine Learning Toolbox (ranksum), final section only
%
% INPUTS
%   sessions   Table in the workspace (or loaded from SESSION_FILE) with one
%              row per imaging session. Required columns are named in the
%              settings below (participant ID, timepoint, and, for the group
%              comparison, a 0/1 group indicator).
%   MTR maps   Template-space MTR images produced by
%              01_normalize_mtr_to_template.ipynb:
%                <MTR_ROOT>/TP<timepoint>/ANTs_norm/<participant ID>.nii.gz
%   ROI masks  One .nii.gz mask per ROI, on the same voxel grid as the MTR
%              maps. Any nonzero voxel is treated as inside the ROI.
%
% OUTPUTS
%   sessions                  Input table with one new column per ROI
%                             containing the mean MTR for that session.
%   exclusion                 Long-format table: one row per session x ROI
%                             with voxel counts (see column list below).
%   <OUTPUT_DIR>/roi_mtr_by_session.csv
%   <OUTPUT_DIR>/roi_voxel_exclusion_by_session.csv
%   <OUTPUT_DIR>/roi_voxel_exclusion_group_comparison.csv  (final section)

%% ---------------- Settings ----------------
NIFTI_TOOLBOX_DIR = '<path/to/NIfTI_toolbox>';
SESSION_FILE      = '<path/to/session_table.mat>';   % must contain a table named "data"
MTR_ROOT          = '<path/to/MTR_data>';           % contains TP0 ... TP4 folders
ROI_DIR           = '<path/to/ROI_masks>';
OUTPUT_DIR        = '<path/to/output>';

ID_COLUMN         = 'MRN';        % column with participant IDs used in file names
TIMEPOINT_COLUMN  = 'TimePoint';  % column with timepoint index (0-4)
GROUP_COLUMN      = 'PFS';        % 0/1 column (1 = PFS); used only in final section

LOWER_THRESHOLD   = 10;   % pu; voxels at or below are excluded
UPPER_THRESHOLD   = 70;   % pu; voxels at or above are excluded

RUN_GROUP_COMPARISON = true;

addpath(NIFTI_TOOLBOX_DIR);
% Use a session table already in the workspace ("data", as in the original
% analysis), otherwise load it from SESSION_FILE.
if exist('data', 'var') && istable(data)
    sessions = data;
else
    loaded   = load(SESSION_FILE, 'data');
    sessions = loaded.data;
end

%% ---------------- Load ROI masks ----------------
% Masks are loaded once and stored as logical arrays for fast indexing.
roi_files = dir(fullfile(ROI_DIR, '*.nii.gz'));
n_roi     = numel(roi_files);
roi_names = cell(n_roi, 1);
roi_masks = cell(n_roi, 1);

for r = 1:n_roi
    roi_names{r} = erase(roi_files(r).name, '.nii.gz');
    mask_nii     = load_nii(fullfile(ROI_DIR, roi_files(r).name));
    % Any nonzero voxel is inside the ROI. This also binarizes the two
    % probabilistic thalamic masks (Thal_SMA_l, Thal_SMA_r).
    roi_masks{r} = logical(mask_nii.img);
    sessions.(roi_names{r}) = nan(height(sessions), 1);
end

%% ---------------- Extract MTR and count excluded voxels ----------------
n_sessions = height(sessions);
n_total    = zeros(n_sessions, n_roi);   % voxels in the ROI mask
n_kept     = zeros(n_sessions, n_roi);   % voxels used for the mean
n_below    = zeros(n_sessions, n_roi);   % excluded: <= LOWER_THRESHOLD
n_above    = zeros(n_sessions, n_roi);   % excluded: >= UPPER_THRESHOLD
n_missing  = zeros(n_sessions, n_roi);   % excluded: NaN in the MTR map

progress = waitbar(0, 'Extracting ROI values...');
for s = 1:n_sessions
    waitbar(s / n_sessions, progress);

    participant_id = num2str(sessions.(ID_COLUMN)(s));
    timepoint      = num2str(sessions.(TIMEPOINT_COLUMN)(s));
    mtr_file = fullfile(MTR_ROOT, ['TP' timepoint], 'ANTs_norm', [participant_id '.nii.gz']);
    mtr_nii  = load_nii(mtr_file);

    for r = 1:n_roi
        values = double(mtr_nii.img(roi_masks{r}));
        keep   = values > LOWER_THRESHOLD & values < UPPER_THRESHOLD;   % NaN -> false

        sessions{s, roi_names{r}} = mean(values(keep), 'omitnan');

        n_total(s, r)   = numel(values);
        n_kept(s, r)    = nnz(keep);
        n_below(s, r)   = nnz(values <= LOWER_THRESHOLD);
        n_above(s, r)   = nnz(values >= UPPER_THRESHOLD);
        n_missing(s, r) = nnz(isnan(values));
    end
end
close(progress);

% Every voxel must fall into exactly one category.
assert(isequal(n_total, n_kept + n_below + n_above + n_missing), ...
    'Voxel counts do not add up; check thresholds.');

%% ---------------- Assemble exclusion table ----------------
% One row per session x ROI.
[session_idx, roi_idx] = ndgrid(1:n_sessions, 1:n_roi);
session_idx = session_idx(:);
roi_idx     = roi_idx(:);

exclusion = table( ...
    sessions.(ID_COLUMN)(session_idx), ...
    sessions.(TIMEPOINT_COLUMN)(session_idx), ...
    categorical(roi_names(roi_idx)), ...
    n_total(:), n_kept(:), n_below(:), n_above(:), n_missing(:), ...
    'VariableNames', {ID_COLUMN, TIMEPOINT_COLUMN, 'ROI', 'n_total', ...
                      'n_kept', 'n_below_lower', 'n_above_upper', 'n_missing'});
exclusion.pct_excluded = 100 * (1 - exclusion.n_kept ./ exclusion.n_total);

if ~exist(OUTPUT_DIR, 'dir'); mkdir(OUTPUT_DIR); end
writetable(sessions,  fullfile(OUTPUT_DIR, 'roi_mtr_by_session.csv'));
writetable(exclusion, fullfile(OUTPUT_DIR, 'roi_voxel_exclusion_by_session.csv'));

fprintf('Sessions with any excluded voxel: %d of %d\n', ...
    nnz(any(n_kept < n_total, 2)), n_sessions);

% How often each threshold was applied, across all sessions and ROIs
fprintf('Voxels excluded at or below %g pu: %d of %d (%.3f%%)\n', LOWER_THRESHOLD, ...
    sum(n_below(:)), sum(n_total(:)), 100 * sum(n_below(:)) / sum(n_total(:)));
fprintf('Voxels excluded at or above %g pu: %d of %d (%.3f%%), in %d of %d sessions\n', ...
    UPPER_THRESHOLD, sum(n_above(:)), sum(n_total(:)), ...
    100 * sum(n_above(:)) / sum(n_total(:)), nnz(any(n_above > 0, 2)), n_sessions);

%% ---------------- Compare exclusion between groups ----------------
% For each ROI and timepoint, compare the percentage of excluded voxels
% between groups (Wilcoxon rank-sum test). P values are adjusted with the
% Benjamini-Hochberg procedure across all ROI x timepoint tests.
if RUN_GROUP_COMPARISON
    group = sessions.(GROUP_COLUMN)(session_idx);
    timepoints = unique(exclusion.(TIMEPOINT_COLUMN));

    rows = {};
    for r = 1:n_roi
        for t = timepoints'
            in_cell = exclusion.ROI == roi_names{r} & exclusion.(TIMEPOINT_COLUMN) == t;
            pct_group1 = exclusion.pct_excluded(in_cell & group == 1);
            pct_group0 = exclusion.pct_excluded(in_cell & group == 0);
            p = ranksum(pct_group1, pct_group0);
            rows(end+1, :) = {roi_names{r}, t, numel(pct_group1), median(pct_group1), ...
                              numel(pct_group0), median(pct_group0), p}; %#ok<SAGROW>
        end
    end

    comparison = cell2table(rows, 'VariableNames', {'ROI', TIMEPOINT_COLUMN, ...
        'n_group1', 'median_pct_excluded_group1', ...
        'n_group0', 'median_pct_excluded_group0', 'P'});
    comparison.q_BH = bh_adjust(comparison.P);

    writetable(comparison, fullfile(OUTPUT_DIR, 'roi_voxel_exclusion_group_comparison.csv'));
    fprintf('ROI x timepoint cells with group difference (q < 0.05): %d of %d\n', ...
        nnz(comparison.q_BH < 0.05), height(comparison));
end

%% ---------------- Local functions ----------------
function q = bh_adjust(p)
% Benjamini-Hochberg adjusted P values (false discovery rate).
    p = p(:);
    m = numel(p);
    [p_sorted, order] = sort(p);
    q_sorted = p_sorted .* m ./ (1:m)';
    q_sorted = min(1, flipud(cummin(flipud(q_sorted))));
    q = zeros(m, 1);
    q(order) = q_sorted;
end
