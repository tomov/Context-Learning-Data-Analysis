function diag_tab2_legacy(model, idx, legacy_root)
% DIAG_TAB2_LEGACY  Table 2 BIC for one GLM and one subject, but on the ORIGINAL 2016 preprocessed images
% (lab archive: <legacy_root>/<CBS dir>/preproc/swurun*.nii, wBrain.nii, rp_*.txt) instead of our
% re-preprocessed BIDS data. Same code otherwise (ccnl_fmri_glm e20482b, SPM12 r6906, our group mask).
% Writes <DERIV_DIR>/diag_tab2_legacy/bic_m<model>_s<idx>.mat and deletes the GLM directory afterwards
% (only BIC, N, K are kept). Only subjects 1-13 survive in the archive (paper subjects 1 2 4 6 10 11 12 13).
% Run with cwd = repo root:  addpath('pipeline/diagnostics'); diag_tab2_legacy(163, 1, '/path/to/ConLearn/subjects')
legacy_root = char(legacy_root);   % (a MATLAB string here makes SPM's load() fail)
if ischar(model); model = str2double(model); end
if ischar(idx); idx = str2double(idx); end
cfg = setup_paths();
prepare_workdir(cfg);
cd(cfg.work_dir);
EXPT = context_expt();
[~, subjdirs] = context_getSubjectsDirsAndRuns();
d = dir(fullfile(legacy_root, '*'));
d = d([d.isdir] & ~cellfun(@isempty, regexpi({d.name}, sprintf('_con_?%03d$', sscanf(subjdirs{idx}, 'sub-%d')))));
assert(numel(d) == 1, 'no unique legacy directory for %s', subjdirs{idx});
EXPT.subject(idx).datadir = fullfile(legacy_root, d.name, 'preproc');
out_root = fullfile(cfg.deriv_dir, 'diag_tab2_legacy');
EXPT.modeldir = fullfile(out_root, sprintf('glm_m%d_s%d', model, idx));
if exist(EXPT.modeldir, 'dir'); rmdir(EXPT.modeldir, 's'); end
mkdir(EXPT.modeldir);
fprintf('GLM %d subj%d on legacy %s\n', model, idx, EXPT.subject(idx).datadir);
ccnl_fmri_glm(EXPT, model, idx);
cd(cfg.work_dir);
bic = ccnl_bic(EXPT, model, fullfile(cfg.work_dir, 'masks', 'mask.nii'), idx);
L = load(fullfile(EXPT.modeldir, sprintf('model%d', model), sprintf('subj%d', idx), 'SPM.mat'));
[N, K] = size(L.SPM.xX.X);
save(fullfile(out_root, sprintf('bic_m%d_s%d.mat', model, idx)), 'bic', 'N', 'K', 'model', 'idx');
fprintf('BIC = %.1f (N = %d, K = %d)\n', bic, N, K);
rmdir(EXPT.modeldir, 's');
end
