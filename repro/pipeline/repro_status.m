function repro_status(cfg)
% REPRO_STATUS  Table of per-subject progress: BIDS completeness, preprocessing, first-level GLMs.
S = con_subjects();
models = [163 165 162 161 143];
fprintf('%-6s %-5s %-30s %-8s', 'sub', 'good', 'BIDS', 'preproc');
fprintf(' g%-5d', models);
fprintf(' %-6s\n', 'g143ns');
for i = 1:numel(S.num)
    st = bids_subject_status(cfg, S.bids{i}, 0);
    b = 'complete';
    if ~st.complete_imaging || ~st.complete_events; b = ['INCOMPLETE: ' st.reason]; end
    pre = exist(fullfile(cfg.preproc_dir, ['sub-' S.bids{i}], 'PREPROC_DONE'), 'file') > 0;
    fprintf('%-6s %-5d %-30s %-8d', S.bids{i}, ismember(i, S.good_idx), b, pre);
    for m = models
        fprintf(' %-6d', exist(fullfile(cfg.glm_dir, sprintf('model%d', m), sprintf('subj%d', i), 'ResMS.nii'), 'file') > 0);
    end
    fprintf(' %-6d\n', exist(fullfile(cfg.glm_nosmooth_dir, 'model143', sprintf('subj%d', i), 'ResMS.nii'), 'file') > 0);
end
end
