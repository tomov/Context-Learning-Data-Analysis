function out = fig_tab2(cfg)
% Table 2: GLM comparison (BIC from ResMS within masks/mask.nii, Bayesian model selection -> PXP)
% for GLM 1-4 = code 163, 165, 162, 161 via the original show_figure('tab:glms').
rep = run_bic(cfg);
for i = 1:numel(rep.glm)
    out.glms(i).code_glm = rep.glm(i).glmodel;
    out.glms(i).paper_glm = sprintf('GLM %d', i);
    out.glms(i).model = rep.glm(i).model;
    out.glms(i).pxp = rep.pxp(i);
    out.glms(i).bic = rep.glm(i).bic(:)';
end
out.pxp = rep.pxp;
fid = fopen(fullfile(cfg.fig_dir, 'tab2.tsv'), 'w');
fprintf(fid, 'paper_glm\tcode_glm\tmodel\tpxp\n');
for i = 1:numel(out.glms); fprintf(fid, 'GLM %d\t%d\t%s\t%.4f\n', i, out.glms(i).code_glm, out.glms(i).model, out.glms(i).pxp); end
fclose(fid);
fig_write_json(cfg, 'tab2', out);
end
