% Run searchmight on the entire brain
%

function might(subjs_to_run)
% [repro patch] script -> function so one subject can run per Slurm task; see PATCHES.md.
%   subjs_to_run = EXPT subject indices (subset of getGoodSubjects()); default all.
% Searchmight (external/searchmight) is put on the path by setup_paths.m (was a hard-coded Mac addpath).

dirname = 'might';

maskfile = 'masks/mask.nii';
event = 'feedback_onset';
%event = 'trial_onset'; % <-- better, but also kinda different
r = 2.6667; % 4 mm
%r = 6.6667; % 10 mm
%r = 4.6667; % 10 mm

use_tmaps = false; % <-- slightly better if true; but stick with betas for consistency w/ RDMs
use_nosmooth = true; % [repro patch] was false at HEAD; the paper's classifier maps (read by correlate_classifier_with_behavior_3.m) are use_nosmooth=1 

runs = 1:9; 
trials = 6:20;
subjs = getGoodSubjects();
if nargin < 1 || isempty(subjs_to_run); subjs_to_run = subjs; end % [repro patch]
predict_what = 'condition';
%z_score = 'z-run';  % <-- better
%z_score = 'z-run-voxel';  % <-- nothing, though Storey's pFDR fucks up and gives q = 0.048 when none of them are actually significant
z_score = 'z-none';   % <-- actually not bad
%z_score = 'z-manual'; % <-- hack; means manually z-score here; also nothing shows up
%z_score = 'z-random'; % <-- hack; for control, we use random activations

%classifier = 'gnb_searchmight'; % fast GNB; quick-n-dirty; gives weird axial dashes in accuracy maps, probably b/c of the way the scanner takes the images
classifier = 'lda_shrinkage'; % based on Pereira and Botvinick (2010)

if use_tmaps
    get_activations = @get_tmaps;
    load_activations = @load_tmaps;
else
    get_activations = @get_betas;
    load_activations = @load_betas;
end


[mask] = load_mask(maskfile);
% load instead
%
%[meta] = createMetaFromMask(mask); <--- takes forever; load it instead (precomputed)
% [repro patch] might/meta.mat was not in the repo: create it from the mask with Searchmight's createMetaFromMask
if exist('might/meta.mat', 'file'); load('might/meta.mat'); else; meta = createMetaFromMask(load_mask(maskfile)); save('might/meta.mat', 'meta'); end

[data, metadata] = load_data(fullfile('data', 'fmri.csv'), true, getGoodSubjects());

disp('loading betas');
tic
activations = get_activations(maskfile, event, data, metadata, use_nosmooth);
if strcmp(z_score, 'z-manual')
    % z-score each voxel in each run separately
    %
    for subj = subjs 
        for run = runs
            fprintf('z-scoring subject %d, run %d\n', subj, run);
            which_rows = strcmp(data.participant, metadata.allSubjects(subj)) & data.runId == run;
            assert(sum(which_rows) == metadata.trialsPerRun);
            activations(which_rows, :) = zscore(activations(which_rows,:), [], 1);
        end
    end
end
if strcmp(z_score, 'z-random')
    activations = rand(size(activations)); % control
end

toc
dimx = size(mask, 1);
dimy = size(mask, 2); 
dimz = size(mask, 3); 
nvoxels = size(activations, 2);

if use_tmaps
    % some NaN's become 0's in the t-maps
    % note that the betas (and the t-values) can never really be 0
    %
    activations(activations == 0) = NaN;
end

% fix neighbors according to spherical searchlight
%
disp('computing neighbors');
tic
% [repro patch] cache the neighbourhoods (identical for every subject; ~1 h to compute)
nbfile = fullfile(dirname, sprintf('neighbours_r=%.4f_use_nosmooth=%d.mat', r, use_nosmooth));
if exist(nbfile, 'file'); load(nbfile, 'voxelsToNeighbours', 'numberOfNeighbours'); meta.voxelsToNeighbours = voxelsToNeighbours; meta.numberOfNeighbours = numberOfNeighbours; else
[meta.voxelsToNeighbours, meta.numberOfNeighbours] = might_computeNeighborsSphere(meta.colToCoord, r, mask, activations, data.which_rows & data.isTrain);
voxelsToNeighbours = meta.voxelsToNeighbours; numberOfNeighbours = meta.numberOfNeighbours; save(nbfile, 'voxelsToNeighbours', 'numberOfNeighbours', '-v7.3'); end
toc




ams = nan(numel(subjs), nvoxels); % accuracy map for each subject 

alpha = 0.05; % for pFDR q-values
howmany = zeros(nvoxels, 1); % for each voxel, how many subjects have it significant (according to pFDR)

subj_idx = 0;
for subj = subjs 
    subj_idx = subj_idx + 1;
    if ~ismember(subj, subjs_to_run); continue; end % [repro patch]
    rng(subj); % [repro patch] the fold assignment (balanced_folds -> randperm) was unseeded in the original
    fprintf('    subj %d\n', subj);

    [inputs, targets, which_rows] = classify_get_inputs_and_targets_helper(runs, trials, subj, activations, predict_what, z_score, data, metadata);

    [~, labels] = max(targets, [], 2); % from one-hot vector to indices
    % TODO compare w/ balanced folds
    %labelsGroup = data.runId(which_rows); % folds = runs; WRONG -- GNB does not take prior properly into account; need balanced folds
    [labelsGroup, kfolds] = balanced_folds(runs, subj, trials, targets); % 3 balanced folds
    assert(kfolds == 3);

    disp('running searchmight');
    [am,pm] = computeInformationMap(inputs,labels,labelsGroup,classifier,'searchlight', ...
                                    meta.voxelsToNeighbours,meta.numberOfNeighbours);
    ams(subj_idx,:) = am;

    [~, qm] = mafdr(pm'); % Storey (2002)
    howmany = howmany + (qm < alpha);

    disp('saving ouput');
    filename = sprintf('%s_accuracy_%s_subj=%d_folds=%d_r=%.4f_%s_use_nosmooth=%d_use_tmaps=%d.nii', classifier, event, subj, max(labelsGroup), r, z_score, use_nosmooth, use_tmaps);
    % initialize an empty accuracy map
    [~, V, amap] = load_mask(fullfile('masks', 'spmT_0001.nii'));
    V.fname = fullfile(dirname, filename); % change immediately!
    amap(:) = NaN; % clear

    % write accuracy map
    amap(mask) = am * 100;
    spm_write_vol(V, amap);

    % write thresholded map
    am(qm >= alpha) = NaN;
    amap(mask) = am * 100;
    V.fname = strrep(V.fname, '.nii', sprintf('_alpha=%.3f.nii', alpha));
    spm_write_vol(V, amap);

    % write p-value map
    filename = sprintf('%s_p-value_%s_subj=%d_folds=%d_r=%.4f_%s_use_nosmooth=%d_use_tmaps=%d.nii', classifier, event, subj, max(labelsGroup), r, z_score, use_nosmooth, use_tmaps);
    V.fname = fullfile(dirname, filename);
    pmap = nan(size(amap));
    pmap(mask) = pm;
    spm_write_vol(V, pmap);

    % visualize
    %struc = fullfile('masks','mean.nii');
    %%bspmview(V.fname, struc); % [repro patch] no GUI
end


%% write map w/ # subjects for which voxel is significant (with pFDR) based on Pereira & Botvinick 2010
%

% initialize empty countmap 
if ~isequal(sort(subjs_to_run(:)), sort(subjs(:))); return; end % [repro patch] group maps need all subjects in this call
filename = sprintf('%s_accuracy_countmap_%s_folds=%d_r=%.4f_%s_use_nosmooth=%d_use_tmaps=%d.nii', classifier, event, max(labelsGroup), r, z_score, use_nosmooth, use_tmaps);
[~, V, countmap] = load_mask(fullfile('masks', 'spmT_0001.nii'));
countmap(:) = NaN; % clear
V.fname = fullfile(dirname, filename); % change immediately!

% write countmap
%
[h, p, ci, stats] = ttest(ams, 1/3);
countmap(mask) = howmany;
spm_write_vol(V, countmap);

% visualize countmap
struc = fullfile('masks','mean.nii');
%bspmview(V.fname, struc); % [repro patch] no GUI

disp(V.fname);



%% write t-map based on Kriegeskorte & Bandettini 2007 
% note those have lots of negative t-values b/c "chance" is not 1/3 according to the classifier but slightly below it
% so don't use em
%

%{
% initialize empty tmap
filename = sprintf('%s_accuracy_tmap_%s_folds=%d_r=%.4f_%s_use_nosmooth=%d_use_tmaps=%d.nii', classifier, event, max(labelsGroup), r, z_score, use_nosmooth, use_tmaps);
[~, V, tmap] = load_mask(fullfile('masks', 'spmT_0001.nii'));
tmap(:) = NaN; % clear
V.fname = fullfile(dirname, filename); % change immediately!

% write tmap
% for each voxel, t-test subject accuracies against chance 
%
[h, p, ci, stats] = ttest(ams, 1/3);
tmap(mask) = stats.tstat;
spm_write_vol(V, tmap);

% visualize tmap
struc = fullfile('masks','mean.nii');
%bspmview(V.fname, struc); % [repro patch] no GUI

%}
