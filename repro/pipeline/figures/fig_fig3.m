function out = fig_fig3(cfg)
% Figure 3: learning curves (A pilot, B fMRI), model vs subjects, + in-text training-accuracy stats.
% Calls the original show_figure('fig:curves') and show_figure('stats:learning').
close all;
[~] = evalc('show_figure(''fig:curves'')');
f = gcf;
P = fig_extract_axes(f);
fig_save(f, cfg, 'fig3');
names = {'pilot', 'fmri'};
for i = 1:2
    o = P(i).objects;   % plot order in plot_curves_helper: model, then subjects
    out.(names{i}).model_accuracy = o{1}.y;
    out.(names{i}).subject_accuracy = o{2}.y;
end
[txt, rep] = evalc('show_figure(''stats:learning'')');
out.stats_learning = rep;
out.stats_learning_text = last_paragraph(txt);
fig_write_json(cfg, 'fig3', out);
close(f);
end

function p = last_paragraph(txt)
l = strsplit(strtrim(txt), newline);
p = strtrim(l{end});
end
