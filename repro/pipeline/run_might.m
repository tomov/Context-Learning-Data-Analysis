function run_might(cfg, label)
% RUN_MIGHT  Searchmight LDA-shrinkage searchlight classifier (condition decoding at feedback, trials 6-20,
% 3 balanced block folds, r = 2.6667 voxels) on GLM 143 betas from UNSMOOTHED data for one subject, via the
% original might.m (patched into a function). label = BIDS label, or 'prep' to only build might/meta.mat and
% the neighbourhood cache (do this once before running subjects in parallel).
% Needs work/betas/betas_feedback_onset_mask_nosmooth.mat (repro('betas','feedback_onset',1)).
if strcmp(label, 'prep')
    might(-1);
    return;
end
idx = con_subj_index(label);
might(idx);
end
