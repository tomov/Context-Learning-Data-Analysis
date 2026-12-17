function run_group(cfg, model, args)
% RUN_GROUP  First-level contrasts + group one-sample t-tests for a GLM with the original
% ccnl_fmri_con (ccnl-fmri@e20482b) over the paper's 20 subjects. Outputs:
%   glmOutput/model<N>/subj<k>/con_000j.nii, glmOutput/model<N>/con<j>/spmT_0001.nii (+SPM.mat, mask.nii)
% Also creates work/masks/mask.nii (group analysis mask) and work/masks/spmT_0001.nii (header template)
% that the original RSA / classifier code expects but that were not in the original repo.
if nargin < 3; args = {}; end
if ischar(model); model = str2double(model); end
S = con_subjects();
EXPT = context_expt();
for i = 1:numel(S.good_idx)
    d = fullfile(cfg.glm_dir, sprintf('model%d', model), sprintf('subj%d', S.good_idx(i)));
    % estimated = RPV.nii (written at the end of estimation) or GLM_DONE (run_glm / tier-B seeding)
    if ~exist(fullfile(d, 'RPV.nii'), 'file') && ~exist(fullfile(d, 'GLM_DONE'), 'file')
        error('repro:group', 'GLM %d not estimated for subj%d (sub-%s): %s', model, S.good_idx(i), S.bids{S.good_idx(i)}, d);
    end
end
contrasts = glm_contrasts(model);
tierb = ~exist(fullfile(cfg.glm_dir, sprintf('model%d', model), sprintf('subj%d', S.good_idx(1)), 'beta_0001.nii'), 'file');
if tierb
    fprintf('first-level betas absent (tier B): group stats from the shipped first-level contrasts\n');
    ccnl_fmri_con_grouponly(EXPT, model, contrasts, S.good_idx);
else
    ccnl_fmri_con(EXPT, model, contrasts, S.good_idx);
end
cd(cfg.work_dir);
% masks used by the RSA/classifier code (any group con dir has the same mask: intersection of subject masks)
con1 = fullfile(cfg.glm_dir, sprintf('model%d', model), 'con1');
if ~exist(fullfile(cfg.work_dir, 'masks', 'mask.nii'), 'file')
    copyfile(fullfile(con1, 'mask.nii'), fullfile(cfg.work_dir, 'masks', 'mask.nii'));
    fprintf('created masks/mask.nii from %s\n', con1);
end
if ~exist(fullfile(cfg.work_dir, 'masks', 'spmT_0001.nii'), 'file')
    copyfile(fullfile(con1, 'spmT_0001.nii'), fullfile(cfg.work_dir, 'masks', 'spmT_0001.nii'));
end
end
