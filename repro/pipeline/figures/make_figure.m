function status = make_figure(cfg, name)
% MAKE_FIGURE  Produce one figure/table (or 'all') into FIG_DIR as PNG+PDF and JSON (+TSV for tables).
%   fig3 fig4 tab1           behavior/model (need only data/*.csv + results/*.mat; seconds)
%   fig5 tab2 tab3 tab4      need GLMs 161/162/163/165 + group stats
%   fig6 tab5                6B/C from results/correlate_classifier_with_behavior_3.mat; 6A/Table 5 peaks need RSA
% Must run in the work dir (repro.m calls prepare_workdir first).
%#function fig_fig3 fig_fig4 fig_tab1 fig_fig5 fig_tab2 fig_tab34 fig_fig6 fig_tab5 show_figure
all_names = {'fig3', 'fig4', 'tab1', 'fig6', 'tab5', 'fig5', 'tab2', 'tab3', 'tab4'};
if strcmp(name, 'all'); names = all_names; else; names = {name}; end
if ~exist(cfg.fig_dir, 'dir'); mkdir(cfg.fig_dir); end
status = struct('name', names, 'ok', false, 'message', '');
for i = 1:numel(names)
    t0 = tic;
    try
        switch names{i}
            case 'fig3'; fig_fig3(cfg);
            case 'fig4'; fig_fig4(cfg);
            case 'tab1'; fig_tab1(cfg);
            case 'fig5'; fig_fig5(cfg);
            case 'tab2'; fig_tab2(cfg);
            case {'tab3', 'tab4'}; fig_tab34(cfg, names{i});
            case 'fig6'; fig_fig6(cfg);
            case 'tab5'; fig_tab5(cfg);
            otherwise; error('repro:figure', 'unknown figure %s (valid: %s)', names{i}, strjoin(all_names, ' '));
        end
        status(i).ok = true;
        status(i).message = sprintf('done in %.0f s', toc(t0));
    catch err
        status(i).message = err.message;
        fprintf(2, 'FAILED %s: %s\n', names{i}, getReport(err, 'extended', 'hyperlinks', 'off'));
        if numel(names) == 1; rethrow(err); end
    end
    cd(cfg.work_dir); close all;
end
fid = fopen(fullfile(cfg.fig_dir, 'make_figure_status.tsv'), 'a');
for i = 1:numel(status); fprintf(fid, '%s\t%s\t%d\t%s\n', datestr(now, 31), status(i).name, status(i).ok, status(i).message); end
fclose(fid);
end
