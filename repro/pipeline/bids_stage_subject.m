function datadir = bids_stage_subject(cfg, label, force)
% BIDS_STAGE_SUBJECT  Stage one BIDS subject into the layout ccnl_fmri_preproc expects:
%   <DERIV_DIR>/preproc/sub-XX/struct.nii   <- anat/sub-XX_T1w.nii.gz        (gunzipped copy)
%   <DERIV_DIR>/preproc/sub-XX/run00R.nii   <- func/sub-XX_task-contextlearning_run-0R_bold.nii.gz
% Run order = BIDS run order (= original acquisition/run order). Field maps / sbref are not used
% (the original pipeline used realign & unwarp without field maps, and no slice-timing correction).
if nargin < 3; force = false; end
[idx, label] = con_subj_index(label);
S = con_subjects();
sub = ['sub-' label];
src = fullfile(cfg.bids_dir, sub);
datadir = fullfile(cfg.preproc_dir, sub);
if force && exist(datadir, 'dir'); rmdir(datadir, 's'); end
if ~exist(datadir, 'dir'); mkdir(datadir); end
pairs = {fullfile(src, 'anat', [sub '_T1w.nii.gz']), fullfile(datadir, 'struct.nii')};
for r = 1:S.nRuns(idx)
    pairs(end+1, :) = {fullfile(src, 'func', sprintf('%s_task-contextlearning_run-%02d_bold.nii.gz', sub, r)), ...
                       fullfile(datadir, sprintf('run%03d.nii', r))}; %#ok<AGROW>
end
for i = 1:size(pairs, 1)
    [in, out] = pairs{i, :};
    if exist(out, 'file'); continue; end
    if ~exist(in, 'file'); error('repro:bids', 'Missing BIDS file %s', in); end
    tmpd = [out '.tmp']; if exist(tmpd, 'dir'); rmdir(tmpd, 's'); end
    mkdir(tmpd);
    f = gunzip(in, tmpd);
    movefile(f{1}, out);
    rmdir(tmpd, 's');
    fprintf('staged %s -> %s\n', in, out);
end
end
