function cfg = repro_config()
% REPRO_CONFIG  All paths/settings for the CON reproduction, read from environment variables.
%
%   BIDS_DIR      raw BIDS dataset (OpenNeuro download)            default: the enclosing dataset (see below)
%   DERIV_DIR     where all outputs go (preproc, GLMs, RSA, ...)  default <repo>/derivatives, or ~/con-repro-out
%                 when the repo sits inside the dataset
%   CON_TIERB_DIR tier-B derivative (first-level contrasts, ResMS, SPM.mat, Searchmight maps)
%                 default <dataset>/derivatives/con-repro (or BIDS_DIR/derivatives/con-repro) when present
%   ARTIFACT_DIR  cached small intermediates                       default <repo>/artifacts
%   SPM_DIR       SPM12 r6906 directory                             default <repo>/deps/spm12
%   FIG_DIR       figure/table output dir                           default <repo>/figures (DERIV_DIR/figures if compiled)
%   NCPU          number of computational threads                   default 1
%   BEHAV_SOURCE  where GLMs/figures read the behavioral data from:
%                   'bids'     (default if BIDS_DIR/sub-01 exists) data/fmri.csv is regenerated from BIDS *_events.tsv
%                   'csv'      (default otherwise) the original data/fmri.csv shipped with the analysis code
%                   'bids+csv' BIDS where available, original csv for subjects not (yet) in BIDS (testing only)
%   KEEP_INTERMEDIATE  1 = keep raw run copies and u* (unwarped) images after preprocessing (default 0)

root = fileparts(mfilename('fullpath'));
cfg.root = root;
cfg.deployed = isdeployed;

% Inside the OpenNeuro dataset (<dataset>/code/con-repro, run in the user's own MATLAB) the defaults point
% at the dataset itself: BIDS_DIR = <dataset> (its dataset_description.json says DatasetType raw), tier B =
% <dataset>/derivatives/con-repro, and all outputs go OUTSIDE the dataset, to ~/con-repro-out.
% The compiled binary/container is unaffected (its paths come from the Dockerfile env vars).
cfg.dataset_dir = '';
if ~isdeployed
    ds = fileparts(fileparts(root));
    if is_raw_bids(ds); cfg.dataset_dir = ds; end
end
if isempty(cfg.dataset_dir)
    def_bids = fullfile(root, '..', 'bids'); def_deriv = fullfile(root, 'derivatives'); def_tierb = '';
else
    home = getenv('HOME'); if isempty(home); home = getenv('USERPROFILE'); end
    if isempty(home); home = tempdir; end
    def_bids = cfg.dataset_dir; def_deriv = fullfile(home, 'con-repro-out');
    def_tierb = fullfile(cfg.dataset_dir, 'derivatives', 'con-repro');
    if ~exist(def_tierb, 'dir'); def_tierb = ''; end
end
cfg.bids_dir     = envor('BIDS_DIR', def_bids);
cfg.deriv_dir    = envor('DERIV_DIR', def_deriv);
if isempty(def_tierb) && exist(fullfile(cfg.bids_dir, 'derivatives', 'con-repro', 'glmOutput'), 'dir')
    def_tierb = fullfile(cfg.bids_dir, 'derivatives', 'con-repro');   % e.g. the dataset mounted in the container
end
cfg.tierb_dir    = envor('CON_TIERB_DIR', def_tierb);
cfg.artifact_dir = envor('ARTIFACT_DIR', fullfile(root, 'artifacts'));
cfg.spm_dir      = envor('SPM_DIR', fullfile(root, 'deps', 'spm12'));
if cfg.deployed; cfg.spm_dir = fullfile(root, 'deps', 'spm12'); end  % compiled: SPM is inside the CTF
if cfg.deployed || ~isempty(cfg.dataset_dir)
    cfg.fig_dir  = envor('FIG_DIR', fullfile(cfg.deriv_dir, 'figures'));
else
    cfg.fig_dir  = envor('FIG_DIR', fullfile(root, 'figures'));
end
cfg.ncpu         = str2double(envor('NCPU', '1'));
def_behav = 'csv';   % no BIDS data at hand -> the original fmri.csv shipped with the analysis code
if exist(fullfile(cfg.bids_dir, 'sub-01'), 'dir'); def_behav = 'bids'; end
cfg.behav_source = envor('BEHAV_SOURCE', def_behav);
cfg.keep_intermediate = strcmp(envor('KEEP_INTERMEDIATE', '0'), '1');

cfg.code_dir     = fullfile(root, 'code');
cfg.expected_dir = fullfile(root, 'expected');
cfg.work_dir     = fullfile(cfg.deriv_dir, 'work');      % cwd for the original analysis code (data/, results/, masks/, rdms/, might/, betas/)
cfg.preproc_dir  = fullfile(cfg.deriv_dir, 'preproc');   % per-subject SPM preprocessing (sub-XX/)
cfg.glm_dir      = fullfile(cfg.deriv_dir, 'glmOutput'); % = EXPT.modeldir (smoothed data)
cfg.glm_nosmooth_dir = fullfile(cfg.deriv_dir, 'glmOutput_nosmooth');
cfg.log_dir      = fullfile(cfg.deriv_dir, 'logs');
end

function v = envor(name, default)
v = getenv(name);
if isempty(v); v = default; end
end

function tf = is_raw_bids(ds)
% true if ds/dataset_description.json exists and its DatasetType is "raw" (the BIDS default if absent)
tf = false;
f = fullfile(ds, 'dataset_description.json');
if ~exist(f, 'file'); return; end
try
    j = jsondecode(fileread(f));
    tf = ~isfield(j, 'DatasetType') || strcmpi(j.DatasetType, 'raw');
catch
    tf = false;
end
end
