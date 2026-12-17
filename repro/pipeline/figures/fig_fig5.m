function out = fig_fig5(cfg)
% Figure 5: group t-maps (p < .001 voxelwise, whole-brain cluster FWE .05) rendered on the inflated surface.
%   A: GLM 1 (code 163): KL_structures, KL_weights, KL_structures - KL_weights
%   B: GLM 3 (code 162): KL_clusters, CPE (PEs), KL_clusters - PEs
% The original panels were bspmview screenshots (expected/original_panels/glm16*_*.png).
maps = {163, 'KL_structures'; 163, 'KL_weights'; 163, 'KL_structures - KL_weights'; ...
        162, 'KL_clusters'; 162, 'PEs'; 162, 'KL_clusters - PEs'};
S = con_subjects(); df = numel(S.good_idx) - 1;
imgs = cell(1, size(maps, 1));
for i = 1:size(maps, 1)
    [model, con] = maps{i, :};
    tmap = contrast_tmap(cfg, model, con);
    tag = sprintf('glm%d_%s', model, strrep(strrep(con, ' ', ''), '-', '-'));
    [f, info] = render_brain_map(tmap, struct('p', 0.001, 'direct', '+/-', 'alpha', 0.05));
    info.extent_threshold = bspm_cluster_correct(tmap, df, '+/-', 0.001, 0.05);
    fig_save(f, cfg, ['fig5_' tag]);
    close(f);
    imgs{i} = imread(fullfile(cfg.fig_dir, ['fig5_' tag '.png']));
    k = matlab.lang.makeValidName(tag);
    out.(k) = rmfield(info, 'region');
    out.(k).region = info.region;
    out.(k).tmap = tmap;
end
% composite 2 x 3
f = figure('Visible', 'off', 'Color', 'k', 'Position', [0 0 1500 640]);
titles = {'KL_{structures}', 'KL_{weights}', 'KL_{structures} - KL_{weights}', 'KL_{clusters}', 'CPE', 'KL_{clusters} - CPE'};
for i = 1:6
    ax = subplot(2, 3, i);
    image(ax, imgs{i}); axis(ax, 'image', 'off');
    title(ax, titles{i}, 'Color', 'w', 'FontSize', 12);
end
annotation(f, 'textbox', [0 0.9 0.05 0.1], 'String', 'A', 'Color', 'w', 'FontSize', 20, 'FontWeight', 'bold', 'EdgeColor', 'none');
annotation(f, 'textbox', [0 0.42 0.05 0.1], 'String', 'B', 'Color', 'w', 'FontSize', 20, 'FontWeight', 'bold', 'EdgeColor', 'none');
fig_save(f, cfg, 'fig5');
close(f);
fig_write_json(cfg, 'fig5', out);
end

function tmap = contrast_tmap(cfg, model, con)
d = fullfile(cfg.glm_dir, sprintf('model%d', model));
c = load(fullfile(d, 'contrasts.mat'));
ix = find(strcmp(c.contrasts, con));
if isempty(ix); error('repro:fig', 'contrast %s not found for GLM %d (run repro(''group'', %d))', con, model, model); end
tmap = fullfile(d, sprintf('con%d', ix), 'spmT_0001.nii');
end
