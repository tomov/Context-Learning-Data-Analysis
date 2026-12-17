function out = fig_tab34(cfg, which)
% Tables 3 / 4: cluster peak tables (AAL2 labels, BA, extent, peak t, MNI) for
%   tab3: GLM 1 (code 163) KL_structures - KL_weights;  tab4: GLM 3 (code 162) KL_clusters - PEs
% via the original extract_results_table('AAL2', 'peak', EXPT, glm, contrast, .001, '+/-', .05, 20, 1)
% (show_figure 'tab:glm1' / 'tab:glm4' minus the bspmview GUI call).
switch which
    case 'tab3'; model = 163; con = 'KL_structures - KL_weights';
    case 'tab4'; model = 162; con = 'KL_clusters - PEs';
end
EXPT = context_expt();
[txt, T] = evalc('extract_results_table(''AAL2'', ''peak'', EXPT, model, con, 0.001, ''+/-'', 0.05, 20, 1)');
out = table_struct(T);
S = con_subjects();
c = load(fullfile(cfg.glm_dir, sprintf('model%d', model), 'contrasts.mat'));
tmap = fullfile(cfg.glm_dir, sprintf('model%d', model), sprintf('con%d', find(strcmp(c.contrasts, con))), 'spmT_0001.nii');
out.min_cluster_extent = bspm_cluster_correct(tmap, numel(S.good_idx) - 1, '+/-', 0.001, 0.05);
out.latex = txt;
write_tsv(cfg, which, T);
fig_write_json(cfg, which, out);
end

function out = table_struct(T)
out.rows = struct('sign', T(:, 1), 'region', T(:, 2), 'BA', T(:, 3), 'extent', T(:, 4), 't', T(:, 5), ...
    'x', T(:, 6), 'y', T(:, 7), 'z', T(:, 8));
end

function write_tsv(cfg, name, T)
fid = fopen(fullfile(cfg.fig_dir, [name '.tsv']), 'w');
fprintf(fid, 'sign\tregion\tBA\textent\tt\tx\ty\tz\n');
for i = 1:size(T, 1)
    fprintf(fid, '%s\t%s\t%s\t%d\t%.3f\t%d\t%d\t%d\n', T{i, 1}, T{i, 2}, num2str(T{i, 3}), T{i, 4}, T{i, 5}, T{i, 6}, T{i, 7}, T{i, 8});
end
fclose(fid);
end
