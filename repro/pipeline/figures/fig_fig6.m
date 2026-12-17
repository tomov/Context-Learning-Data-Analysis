function out = fig_fig6(cfg)
% Figure 6. A: searchlight RSA t-map for the posterior over causal structures at feedback onset
% (p < .001, cluster FWE .05; rendered like the bspmview screenshot). B, C: between-subject correlation of
% peak LDA classification accuracy (L inferior parietal gyrus = ROI 3, R anterior insula = ROI 5) with test
% choice log-likelihood -- plotted exactly as show_figure('fig:rsa').
% Data for B/C: results/correlate_classifier_with_behavior_3.mat (published values; shipped artifact) and,
% if present, results/correlate_classifier_with_behavior_3_recomputed.mat (from repro('classifier_behavior')).
src = 'results/correlate_classifier_with_behavior_3.mat';
out.BC_source = 'published cache (artifacts/results/correlate_classifier_with_behavior_3.mat)';
if strcmp(getenv('FIG6_SOURCE'), 'recomputed')
    src = 'results/correlate_classifier_with_behavior_3_recomputed.mat';
    out.BC_source = 'recomputed (repro classifier_behavior)';
end
L = load(src, 'roi'); roi = L.roi;
tmap = fullfile(cfg.work_dir, 'rdms', 'M1M2M1_4mm', 'searchlight_tmap_posterior_feedback_onset.nii');

f = figure('Visible', 'off', 'Position', [100 100 653 162] * 1.6, 'Color', 'w');
fontsize = 12;
ax = subplot(1, 3, 1, 'position', [0.0500 0.1000 0.2934 0.8150]);
if exist(tmap, 'file') && exist(fullfile(fileparts(tmap), 'SPM.mat'), 'file')
    [fA, info] = render_brain_map(tmap, struct('p', 0.001, 'direct', '+', 'alpha', 0.05));
    fig_save(fA, cfg, 'fig6A'); close(fA);
    image(ax, imread(fullfile(cfg.fig_dir, 'fig6A.png'))); axis(ax, 'image', 'off');
    out.A = rmfield(info, 'region'); out.A.region = info.region;
else
    axis(ax, 'off'); text(ax, 0.5, 0.5, {'RSA t-map not computed yet', '(repro rsa / rsa\_show)'}, 'HorizontalAlignment', 'center');
    out.A = 'not computed';
end
title(ax, 'Posterior over structures', 'FontSize', fontsize);
which = [3 5];
roi_names = {'Inferior parietal gyrus (L)', 'Anterior insula (R)'};
plot_idx = 1;
for i = which
    plot_idx = plot_idx + 1;
    subplot(1, 3, plot_idx);
    scatter(roi(i).subj_accs, roi(i).subj_logliks);
    lsline;
    xlabel('accuracy'); ylabel('test choice log lik');
    title(roi_names{plot_idx - 1}, 'interpreter', 'none');
    str = sprintf('r = %.2f, p = %.3f', roi(i).r, roi(i).p);
    if i == which(1); text(54, -1.25, str, 'FontSize', 9); else; text(49, -1.25, str, 'FontSize', 9); end
    k = sprintf('roi%d', i);
    out.(k).name = roi(i).name; out.(k).r = roi(i).r; out.(k).p = roi(i).p;
    out.(k).subj_accs = roi(i).subj_accs; out.(k).subj_logliks = roi(i).subj_logliks;
end
fig_save(f, cfg, 'fig6');
close(f);
fig_write_json(cfg, 'fig6', out);
end
