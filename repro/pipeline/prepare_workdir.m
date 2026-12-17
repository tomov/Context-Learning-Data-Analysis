function prepare_workdir(cfg, rebuild_behav)
% PREPARE_WORKDIR  Create <DERIV_DIR>/work, the working directory in which the ORIGINAL analysis code
% runs (it uses paths relative to its repo root: data/, results/, masks/, atlases/, rdms/, might/, betas/),
% and cd into it.
%   data/fmri.csv  regenerated from BIDS (BEHAV_SOURCE=bids, default), or the original file (csv)
%   data/pilot.csv the behavioral pilot (not part of the BIDS dataset; shipped with the code)
%   results/       model fits & caches, copied from ARTIFACT_DIR/results (never overwritten here)
%   masks/         mean.nii (from the code), mask.nii (group GLM mask, created by repro('group',...))
%   atlases/       symlink/copy of code/atlases (AAL2 etc. for peak tables)
if nargin < 2; rebuild_behav = false; end
w = cfg.work_dir;
dirs = {'data', 'results', 'masks', 'rdms', 'might', 'betas', 'figures'};
for i = 1:numel(dirs)
    if ~exist(fullfile(w, dirs{i}), 'dir'); mkdir(fullfile(w, dirs{i})); end
end
seed_cached(cfg);   % tier A / tier B intermediates, if shipped (never overwrites)
% atlases
% (a compiled binary's code_dir lives in its per-run MCR cache, so deployed runs copy the 20 MB instead of
% linking, and a dangling link left by an earlier run is replaced)
dst = fullfile(w, 'atlases');
if ~exist(dst, 'dir')
    src = fullfile(cfg.code_dir, 'atlases');
    system(sprintf('rm -f "%s"', dst));   % dangling symlink, if any (exist() is false for those)
    ok = 1;
    if ~isdeployed; ok = system(sprintf('ln -s "%s" "%s"', src, dst)); end
    if ok ~= 0; copyfile(src, dst); end
end
% masks/mean.nii
if ~exist(fullfile(w, 'masks', 'mean.nii'), 'file')
    copyfile(fullfile(cfg.code_dir, 'masks', 'mean.nii'), fullfile(w, 'masks', 'mean.nii'));
end
% results (cached fits); a locally recomputed file in work/results is never clobbered
r = dir(fullfile(cfg.artifact_dir, 'results', '*.mat'));
for i = 1:numel(r)
    dst = fullfile(w, 'results', r(i).name);
    if ~exist(dst, 'file'); copyfile(fullfile(r(i).folder, r(i).name), dst); end
end
% behavior
pilot = fullfile(w, 'data', 'pilot.csv');
if ~exist(pilot, 'file'); copyfile(fullfile(cfg.code_dir, 'data', 'pilot.csv'), pilot); end
fmri = fullfile(w, 'data', 'fmri.csv');
stamp = fullfile(w, 'data', 'fmri.csv.source');
src_ok = exist(stamp, 'file') && strcmp(strtrim(fileread(stamp)), cfg.behav_source);
if rebuild_behav || ~exist(fmri, 'file') || ~src_ok || strcmp(cfg.behav_source, 'bids+csv')
    switch cfg.behav_source
        case 'csv'
            tmp = sprintf('%s.tmp.%d.%s', fmri, feature('getpid'), char(java.util.UUID.randomUUID().toString()));
            copyfile(fullfile(cfg.code_dir, 'data', 'fmri.csv'), tmp);  % unique tmp + rename: safe for concurrent jobs
            movefile(tmp, fmri, 'f');
        case {'bids', 'bids+csv'}
            bids_to_fmri_csv(cfg, fmri, cfg.behav_source);
        otherwise
            error('repro:config', 'BEHAV_SOURCE must be bids, csv or bids+csv');
    end
    tmp = sprintf('%s.tmp.%d', stamp, feature('getpid'));
    fid = fopen(tmp, 'w'); fprintf(fid, '%s\n', cfg.behav_source); fclose(fid); movefile(tmp, stamp, 'f');
end
cd(w);
end
