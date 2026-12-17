function out = fig_fig4(cfg)
% Figure 4: (A) model posterior over structures M1/M2/M3 after training (trial 20) per condition;
% (B) test-trial choice probabilities: model (bars), pilot (gray) & fMRI (black) subjects (+-within-subject SEM).
% + in-text generalization t-tests (original code uses ttest2, df = 38) and model-vs-subject correlation.
close all;
[~] = evalc('show_figure(''fig:behavior'')');
f = gcf;
P = fig_extract_axes(f);
fig_save(f, cfg, 'fig4');
conds = {'irrelevant_context', 'modulatory_context', 'irrelevant_cue'};
% panel A: 3 bar series (M1, M2, M3), x = condition
A = P(1).objects;
post = zeros(3, 3);
for s = 1:3; post(:, s) = A{s}.y(:); end
out.A_posterior_rows_condition_cols_M1_M2_M3 = post;
out.A_conditions = conds;
% panel B: 4 bar series (x1c1 x1c3 x3c1 x3c3) then errorbar/plot for pilot and fMRI
B = P(2).objects;
bars = B(cellfun(@(o) strcmp(o.type, 'bar'), B));
model = zeros(3, 4);
for s = 1:4; model(:, s) = bars{s}.y(:); end
out.B_model_rows_condition_cols_x1c1_x1c3_x3c1_x3c3 = model;
eb = B(cellfun(@(o) strcmp(o.type, 'errorbar'), B));
out.B_pilot_mean = reshape(eb{1}.y, 4, 3)';
out.B_pilot_wse = reshape(eb{1}.err, 4, 3)';
out.B_fmri_mean = reshape(eb{2}.y, 4, 3)';
out.B_fmri_wse = reshape(eb{2}.err, 4, 3)';
[txt, rep] = evalc('show_figure(''stats:generalization'')');
out.stats_generalization = rep;
[~, r, p] = evalc('get_test_choice_correlations(fullfile(''results'', ''fit_params_results_M1M2M1_25nstarts_tau_w0.mat''), 1, logical([1 1 0 1 0]))');
out.model_vs_fmri_r = r;
out.model_vs_fmri_p = p;
fig_write_json(cfg, 'fig4', out);
close(f);
end
