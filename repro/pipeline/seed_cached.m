function seed_cached(cfg)
% SEED_CACHED  Fill DERIV_DIR with shipped intermediates so that later stages can start from them.
% Only files that do not exist yet are written (results computed locally are never overwritten).
%   tier A  (ARTIFACT_DIR/tmaps, in the repo): group t-maps + SPM.mat/mask/contrasts of GLMs 163/162, the RSA
%           t-map and the group mask -> Fig 5, Fig 6A, Tables 3-5 without any fMRI processing
%   tier B  (CON_TIERB_DIR, default <dataset>/derivatives/con-repro): first-level con images, ResMS, mask,
%           SPM.mat of GLMs 163/165/162/161 and the Searchmight accuracy maps -> repro group / bic (Table 2) /
%           classifier_behavior without preprocessing or first-level GLMs
% Set CON_USE_CACHE=0 to skip seeding (recompute everything from BIDS).
if strcmp(getenv('CON_USE_CACHE'), '0'); return; end
n = 0;
% ---- tier B ----
if ~isempty(cfg.tierb_dir) && exist(fullfile(cfg.tierb_dir, 'glmOutput'), 'dir')
    subjdirs = dir(fullfile(cfg.tierb_dir, 'glmOutput', 'model*', 'subj*'));
    for i = 1:numel(subjdirs)
        src = fullfile(subjdirs(i).folder, subjdirs(i).name);
        [~, model] = fileparts(subjdirs(i).folder);
        dst = fullfile(cfg.glm_dir, model, subjdirs(i).name);
        if exist(fullfile(dst, 'GLM_DONE'), 'file'); continue; end
        n = n + copy_dir(src, dst);
        fid = fopen(fullfile(dst, 'GLM_DONE'), 'w'); fprintf(fid, 'seeded from tier B %s\n', src); fclose(fid);
    end
    n = n + copy_dir(fullfile(cfg.tierb_dir, 'might'), fullfile(cfg.work_dir, 'might'));
end
% ---- tier A ----
A = fullfile(cfg.artifact_dir, 'tmaps');
if exist(A, 'dir')
    g = dir(fullfile(A, 'model*_con*'));
    for i = 1:numel(g)
        t = regexp(g(i).name, '^(model\d+)_(con\d+)$', 'tokens', 'once');
        if isempty(t); continue; end
        n = n + copy_dir(fullfile(A, g(i).name), fullfile(cfg.glm_dir, t{1}, t{2}));
    end
    c = dir(fullfile(A, 'model*_contrasts.mat'));
    for i = 1:numel(c)
        m = regexp(c(i).name, '^(model\d+)_contrasts\.mat$', 'tokens', 'once');
        n = n + copy_file(fullfile(A, c(i).name), fullfile(cfg.glm_dir, m{1}, 'contrasts.mat'));
    end
    rsa = fullfile(cfg.work_dir, 'rdms', 'M1M2M1_4mm');
    n = n + copy_dir(fullfile(A, 'rsa'), rsa);
    % cluster correction of the RSA map uses the GLM 163 con1 group SPM.mat + mask (as run_rsa_show does)
    if exist(fullfile(rsa, 'searchlight_tmap_posterior_feedback_onset.nii'), 'file')
        n = n + copy_file(fullfile(cfg.glm_dir, 'model163', 'con1', 'SPM.mat'), fullfile(rsa, 'SPM.mat'));
        n = n + copy_file(fullfile(cfg.glm_dir, 'model163', 'con1', 'mask.nii'), fullfile(rsa, 'mask.nii'));
    end
    n = n + copy_file(fullfile(A, 'group_mask.nii.gz'), fullfile(cfg.work_dir, 'masks', 'mask.nii'));
end
if n > 0; fprintf('seed_cached: %d cached files copied into %s\n', n, cfg.deriv_dir); end
end

function n = copy_dir(src, dst)
n = 0;
if ~exist(src, 'dir'); return; end
f = dir(src); f = f(~[f.isdir]);
for i = 1:numel(f)
    name = regexprep(f(i).name, '\.gz$', '');
    n = n + copy_file(fullfile(src, f(i).name), fullfile(dst, name));
end
end

function n = copy_file(src, dst)
% copy src -> dst (gunzip if src is .gz) unless dst exists
n = 0;
if exist(dst, 'file') || ~exist(src, 'file'); return; end
d = fileparts(dst);
if ~exist(d, 'dir'); mkdir(d); end
if endsWith(src, '.gz')
    tmp = tempname(d); mkdir(tmp);
    out = gunzip(src, tmp);
    movefile(out{1}, dst, 'f'); rmdir(tmp, 's');
else
    copyfile(src, dst);
end
n = 1;
end
