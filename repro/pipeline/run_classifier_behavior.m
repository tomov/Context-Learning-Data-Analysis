function roi = run_classifier_behavior(cfg)
% RUN_CLASSIFIER_BEHAVIOR  Fig 6B/C + Table 5 r/p: original correlate_classifier_with_behavior_3.m
% (RSA clusters -> per-subject peak LDA accuracy -> Pearson r with test-choice log-likelihood).
% Saved as work/results/correlate_classifier_with_behavior_3_recomputed.mat (the published values ship as
% results/correlate_classifier_with_behavior_3.mat and are never overwritten).
roi = correlate_classifier_with_behavior_3();
save(fullfile('results', 'correlate_classifier_with_behavior_3_recomputed.mat'), 'roi');
end
