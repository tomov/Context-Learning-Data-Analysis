function run_rsa_show(cfg)
% RUN_RSA_SHOW  Assemble the searchlight batches into the group t-map
%   work/rdms/M1M2M1_4mm/searchlight_tmap_posterior_feedback_onset.nii   (original rdms_searchlight_show.m:
%   t-values of the posterior-RDM partial Spearman rho across 20 subjects, voxels with FDR q >= .05 removed).
% For cluster-level FWE correction (bspm_cluster_correct) the original placed an SPM.mat + mask.nii next to
% the t-map (undocumented). We copy those of the GLM 163 group analysis (same 20 subjects, df = 19).
w = cfg.work_dir;
run_rsa_show_script();
cd(w);
d = fullfile(w, 'rdms', 'M1M2M1_4mm');
con1 = fullfile(cfg.glm_dir, 'model163', 'con1');
copyfile(fullfile(con1, 'SPM.mat'), fullfile(d, 'SPM.mat'));
copyfile(fullfile(con1, 'mask.nii'), fullfile(d, 'mask.nii'));
fprintf('copied SPM.mat + mask.nii from %s for cluster correction\n', con1);
end

function run_rsa_show_script()
rdms_searchlight_show;   % original script (starts with 'clear all'; isolated in this subfunction)
end
