function run_betas(cfg, event, nosmooth)
% RUN_BETAS  Extract single-trial betas of GLM 143 within masks/mask.nii for all 20 subjects with the
% original get_betas/load_betas (ccnl_get_beta), cached as work/betas/betas_<event>_mask[_nosmooth].mat
% (~9 GB each). event: 'feedback_onset' (RSA + classifier) or 'trial_onset' (RSA). nosmooth: 0/1.
if nargin < 2 || isempty(event); event = 'feedback_onset'; end
if nargin < 3 || isempty(nosmooth); nosmooth = false; end
if ischar(nosmooth); nosmooth = str2double(nosmooth) ~= 0; end
assert(exist('masks/mask.nii', 'file') > 0, 'masks/mask.nii missing -- run repro(''group'', 163) first');
[data, metadata] = load_data(fullfile('data', 'fmri.csv'), true, getGoodSubjects());
get_betas('masks/mask.nii', event, data, metadata, nosmooth);
end
