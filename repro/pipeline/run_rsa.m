function run_rsa(cfg, batch, r)
% RUN_RSA  Searchlight RSA (Fig 6A) for one batch of 10,000 spheres, exactly as rdms_searchlight.sh:
%   batch b (1..22) -> spheres (b-1)*10000+1 .. b*10000, radius r = 2.6667 voxels (4 mm), processed in
%   sub-batches of 1000 by rdms_searchlight (resumable: existing searchlight_weights_<s>-<e>.mat are skipped).
% Needs work/betas/betas_{trial,feedback}_onset_mask.mat (repro('betas', ...)) and masks/mask.nii.
if nargin < 3 || isempty(r); r = 2.6667; end
if ischar(batch); batch = str2double(batch); end
if ischar(r); r = str2double(r); end
dirname = fullfile('rdms', 'M1M2M1_4mm');
if ~exist(dirname, 'dir'); mkdir(dirname); end
nvox = nnz(load_mask('masks/mask.nii'));
start_idx = (batch - 1) * 10000 + 1;
end_idx = batch * 10000;
for s = start_idx:1000:end_idx
    e = s + 999;
    if s > nvox; break; end
    f = fullfile(dirname, sprintf('searchlight_weights_%d-%d.mat', s, min(e, nvox)));
    if exist(f, 'file'); fprintf('exists: %s\n', f); continue; end
    fprintf('RANGE %d - %d\n', s, e);
    rdms_searchlight(s, e, r);
end
end
