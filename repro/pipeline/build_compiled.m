function build_compiled(outdir)
% BUILD_COMPILED  Compile repro.m into a standalone binary with mcc (run inside a Slurm job).
%   build_compiled            -> <repo>/mccout/repro (+ run_repro.sh)
% Follows spm_make_standalone: writes SPM's static toolbox/batch listings and Contents.txt into
% deps/spm12 (additions only; r6906 sources unchanged), then compiles with -N (no user path, so
% ~/matlab/startup.m is never bundled) and only the toolboxes the analyses use.
root = fileparts(fileparts(mfilename('fullpath')));
if nargin < 1; outdir = fullfile(root, 'mccout'); end
cfg = setup_paths();
spmdir = cfg.spm_dir;
% ---- SPM static listings (from spm_make_standalone.m, r6906) ----
fid = fopen(fullfile(spmdir, 'config', 'spm_cfg_static_tools.m'), 'wt');
fprintf(fid, 'function values = spm_cfg_static_tools\n');
fprintf(fid, '%% Static listing of all batch configuration files in the SPM toolbox folder\n');
tbxdir = fullfile(spmdir, 'toolbox');
d = dir(tbxdir); d = {d([d.isdir]).name}; d = d(~startsWith(d, '.')); d = [{''} d];
ft = {};
for i = 1:numel(d)
    di = dir(fullfile(tbxdir, d{i})); di = {di(~[di.isdir]).name};
    ft = [ft; di(~cellfun('isempty', regexp(di, '.*_cfg_.*\.m$')))']; %#ok<AGROW>
end
ft = cellfun(@(c) strtok(c, '.'), ft, 'UniformOutput', false);
fprintf(fid, 'values = {%s};\n', sprintf('%s ', ft{:}));
fclose(fid);
cfg_util('dumpcfg');
copyfile(fullfile(spmdir, 'Contents.m'), fullfile(spmdir, 'Contents.txt'));
% ---- compile ----
if ~exist(outdir, 'dir'); mkdir(outdir); end
tb = @(t) fullfile(matlabroot, 'toolbox', t);
cd(root);
% SPM's external/ (FieldTrip, MEG readers) is MEEG-only, and FieldTrip's external/{stats,signal,images} hold
% stand-ins for toolbox functions (binopdf, tcdf, tinv, nanmean, filtfilt, ...). With '-a spm12' they were on the
% deployed path ahead of the toolboxes (binopdf with a vector p failed in classifier_behavior), so bundle SPM
% without external/.
e = dir(spmdir); e = e(~startsWith({e.name}, '.') & ~strcmp({e.name}, 'external'));
spm_a = reshape([repmat({'-a'}, 1, numel(e)); cellfun(@(n) fullfile(spmdir, n), {e.name}, 'UniformOutput', false)], 1, []);
args = {'-m', '-v', '-o', 'repro', '-d', outdir, '-N', ...
    '-p', tb('stats'), '-p', tb('optim'), '-p', tb('signal'), '-p', tb('images'), '-p', tb('bioinfo'), ...
    '-a', fullfile(root, 'repro_config.m'), '-a', fullfile(root, 'setup_paths.m'), ...
    '-a', fullfile(root, 'code'), '-a', fullfile(root, 'pipeline'), '-a', fullfile(root, 'external'), ...
    '-a', fullfile(root, 'expected'), '-a', fullfile(root, 'artifacts'), spm_a{:}, ...
    fullfile(root, 'repro.m')};
fprintf('mcc %s\n', strjoin(args, ' '));
mcc(args{:});
fprintf('built %s\n', fullfile(outdir, 'repro'));
end
