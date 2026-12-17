function out = fig_tab5(cfg)
% Table 5: RSA clusters (AAL2 peak labels; original show_figure('tab:rsa')) + classifier-behavior r, p and
% "adjusted" p = 1-(1-p)^6 (Sidak; the paper text says Bonferroni) from correlate_classifier_with_behavior_3.mat.
L = load(fullfile('results', 'correlate_classifier_with_behavior_3.mat'), 'roi');
for i = 1:numel(L.roi)
    out.published(i).name = L.roi(i).name; out.published(i).r = L.roi(i).r; out.published(i).p = L.roi(i).p;
    out.published(i).p_adj = 1 - (1 - L.roi(i).p)^6;
end
rc = fullfile('results', 'correlate_classifier_with_behavior_3_recomputed.mat');
if exist(rc, 'file')
    R = load(rc, 'roi');
    for i = 1:numel(R.roi)
        out.recomputed(i).name = R.roi(i).name; out.recomputed(i).r = R.roi(i).r; out.recomputed(i).p = R.roi(i).p;
        out.recomputed(i).p_adj = 1 - (1 - R.roi(i).p)^6;
    end
end
tmap = fullfile('rdms', 'M1M2M1_4mm', 'searchlight_tmap_posterior_feedback_onset.nii');
if exist(tmap, 'file')
    [txt, T] = evalc('extract_results_table(''AAL2'', ''peak'', tmap, 0, ''rsa_posterior_dummyname'', 0.001, ''+/-'', 0.05, 20, 1)');
    out.peaks = struct('sign', T(:, 1), 'region', T(:, 2), 'BA', T(:, 3), 'extent', T(:, 4), 't', T(:, 5), ...
        'x', T(:, 6), 'y', T(:, 7), 'z', T(:, 8));
    out.latex = txt;
    S = con_subjects();
    out.min_cluster_extent = bspm_cluster_correct(tmap, numel(S.good_idx) - 1, '+/-', 0.001, 0.05);
else
    out.peaks = 'RSA t-map not computed yet';
end
fig_write_json(cfg, 'tab5', out);
end
