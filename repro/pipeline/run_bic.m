function out = run_bic(cfg)
% RUN_BIC  Table 2: BIC per subject for GLMs 163/165/162/161 (ccnl_bic: N*sum(log ResMS) + K log N
% within masks/mask.nii) and Bayesian model selection (mfit bms) -> PXP.
% Implemented by the original show_figure('tab:glms') (cache: results/show_figure_tab_glms.mat).
[~, rep] = evalc('show_figure(''tab:glms'')');
out = rep;
end
