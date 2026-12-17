function out = fig_tab1(cfg)
% Table 1: model comparison (fitted parameters, fMRI PXP, pilot PXP, Pearson r with fMRI test choices).
% Original show_figure('tab:models'); by default from results/show_figure_tab_models.mat (TAB_MODELS=recompute
% recomputes from fit files -- requires fit_params_results_M1M2M1_separate_25nstarts_tau_w0.mat, see fit_models.m).
close all;
[txt, rep] = evalc('show_figure(''tab:models'')');
m = rep.models;
out.source = getenv('TAB_MODELS');
if isempty(out.source); out.source = 'cached'; end
fid = fopen(fullfile(cfg.fig_dir, 'tab1.tsv'), 'w');
fprintf(fid, 'model\tparams\tpxp_fmri\tpxp_pilot\tr\tp\n');
for i = 1:numel(m)
    out.models(i).name = m(i).name;
    out.models(i).params = m(i).params;
    out.models(i).pxp = rep.pxp(i);
    out.models(i).pilot_pxp = rep.pilot_pxp(i);
    out.models(i).r = m(i).r;
    out.models(i).p = m(i).p;
    fprintf(fid, '%s\t%s\t%.4f\t%.4f\t%.4f\t%.3g\n', m(i).name, mat2str(m(i).params, 4), rep.pxp(i), rep.pilot_pxp(i), m(i).r, m(i).p);
end
fclose(fid);
out.latex = strtrim(txt(strfind(txt, 'Model & params'):end));
fig_write_json(cfg, 'tab1', out);
% also render the table as a figure for convenience
f = figure('Position', [100 100 900 40 + 28 * numel(m)], 'Visible', 'off');
t = uitable(f, 'Data', [{m.name}', cellfun(@(x) mat2str(x, 4), {m.params}', 'UniformOutput', false), ...
    num2cell(rep.pxp(:)), num2cell(rep.pilot_pxp(:)), num2cell([m.r]'), num2cell([m.p]')], ...
    'ColumnName', {'Model', 'Parameters', 'PXP (fMRI)', 'PXP (pilot)', 'r', 'p'}, ...
    'Units', 'normalized', 'Position', [0 0 1 1]); %#ok<NASGU>
try
    fig_save(f, cfg, 'tab1');
catch err
    warning('could not render tab1 as image: %s', err.message);
end
close(f);
end
