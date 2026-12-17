function run_glm(cfg, model, subs, nosmooth)
% RUN_GLM  First-level GLM <model> for the given BIDS subject labels with the original
% ccnl_fmri_glm (or the re-implemented ccnl_fmri_glm_nosmooth) and context_create_multi.m.
% Paper GLM 1/2/3/4 = code GLM 163/165/162/161; GLM 143 = per-trial betas for RSA / classifier.
% Resumable: a subject is skipped if its ResMS.nii exists (delete the subjN dir to force a rerun).
% Must be called with cwd = work dir (prepare_workdir) because context_create_multi reads data/ & results/.
if nargin < 4; nosmooth = false; end
if ischar(model); model = str2double(model); end
EXPT = context_expt();
mdir = cfg.glm_dir;
if nosmooth; mdir = cfg.glm_nosmooth_dir; end
for i = 1:numel(subs)
    [idx, label] = con_subj_index(subs{i});
    out = fullfile(mdir, sprintf('model%d', model), sprintf('subj%d', idx));
    % finished = GLM_DONE marker (written below), or (older runs) RPV.nii present and SPM.mat saved after ResMS.nii;
    % a job killed during estimation leaves ResMS.nii but an unestimated SPM.mat
    if glm_done(out)
        fprintf('GLM %d sub-%s (subj%d) already estimated -- skipping\n', model, label, idx);
        continue;
    end
    pre = fullfile(cfg.preproc_dir, ['sub-' label], 'PREPROC_DONE');
    if ~exist(pre, 'file')
        error('repro:glm', 'sub-%s is not preprocessed yet (%s missing)', label, pre);
    end
    if exist(out, 'dir')   % leftovers of an interrupted run: SPM would stop at the existing SPM.mat
        fprintf('removing incomplete %s\n', out);
        rmdir(out, 's');
    end
    t0 = tic;
    if nosmooth
        ccnl_fmri_glm_nosmooth(EXPT, model, idx);
    else
        ccnl_fmri_glm(EXPT, model, idx);
    end
    cd(cfg.work_dir);
    fprintf('GLM %d sub-%s (subj%d) done in %.1f min -> %s\n', model, label, idx, toc(t0)/60, out);
    fid = fopen(fullfile(out, 'GLM_DONE'), 'w'); fprintf(fid, '%s\n', datestr(now)); fclose(fid);
end
end

function ok = glm_done(out)
ok = exist(fullfile(out, 'GLM_DONE'), 'file') > 0;
if ok || ~exist(fullfile(out, 'RPV.nii'), 'file') || ~exist(fullfile(out, 'SPM.mat'), 'file') || ...
        ~exist(fullfile(out, 'ResMS.nii'), 'file')
    return;
end
a = dir(fullfile(out, 'SPM.mat')); b = dir(fullfile(out, 'ResMS.nii'));
ok = a.datenum >= b.datenum;
end
