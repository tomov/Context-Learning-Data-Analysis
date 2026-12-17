function cfg = setup_paths(spm_dir)
% SETUP_PATHS  Put the repo code, vendored dependencies and SPM12 on the MATLAB path.
%
%   setup_paths            % SPM from $SPM_DIR or <repo>/deps/spm12 (run ./get_deps.sh first)
%   setup_paths('/path/to/spm12')
%
% Path order (top = highest priority) mirrors the original setup: SPM, then
% ccnl-fmri / mfit / helpers, then the original analysis code (code/), which
% intentionally shadows some toolbox functions (e.g. its own cvpartition.m).

cfg = repro_config();
if nargin >= 1 && ~isempty(spm_dir)
    cfg.spm_dir = spm_dir;
    setenv('SPM_DIR', spm_dir);
end

% Also done when deployed: every CTF folder is on the path then, but the order (patch overlays and
% code/ shadowing toolbox functions) must be the same as in interactive MATLAB.
root = cfg.root;
if true
    if ~exist(fullfile(cfg.spm_dir, 'spm.m'), 'file')
        error('repro:nospm', 'SPM12 not found at %s. Run ./get_deps.sh or set SPM_DIR.', cfg.spm_dir);
    end
    addpath(cfg.spm_dir);
    addpath(fullfile(cfg.spm_dir, 'config'));
    addpath(fullfile(cfg.spm_dir, 'matlabbatch'));
    addpath(fullfile(root, 'external', 'bspmview'));
    addpath(fullfile(root, 'external', 'searchmight'));   % (lightspeed repmat.mexa64 removed, see PATCHES.md)
    addpath(fullfile(root, 'external', 'helpers'));
    addpath(fullfile(root, 'external', 'mfit'));
    addpath(fullfile(root, 'external', 'ccnl-fmri'));
    addpath(cfg.code_dir);
    addpath(fullfile(root, 'pipeline', 'figures'));
    addpath(fullfile(root, 'pipeline'));
    % bug-fix overlays for SPM12 r6906 (see PATCHES.md) must shadow SPM itself
    addpath(fullfile(root, 'external', 'spm12_patches'));
    addpath(root);
end

% SPM defaults (also initializes the batch system used by ccnl_fmri_con)
spm('defaults', 'fmri');
spm_get_defaults('cmdline', true);
if cfg.ncpu >= 1 && ~isnan(cfg.ncpu)
    maxNumCompThreads(cfg.ncpu);
end
end
