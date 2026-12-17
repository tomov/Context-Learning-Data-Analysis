function diag_extent()
% DIAG_EXTENT  Why the minimum cluster extents (Tables 3/4/5) differ from the paper (211 / 195 / 253).
% The reported "extent threshold" is the third output of bspm_cluster_correct -> spm_uc_clusterFDR, which is
% min(size of the OBSERVED clusters whose RFT cluster-level FWE p <= .05) - i.e. the size of the smallest
% surviving cluster in the map (p < .001 voxelwise, df = 19), not a fixed critical size. For each map this prints
% the smoothness (SPM.xVol.FWHM, resels), the RFT critical cluster size k_crit (smallest k with FWE p <= .05),
% and the observed value; the paper's 211/195/253 must likewise be sizes of its smallest surviving clusters.
% Tab5 (RSA) uses the SPM.mat copied next to the t-map (from GLM 163 con1, see run_rsa_show).
% Run from the repo root inside MATLAB:  addpath('pipeline/diagnostics'); diag_extent
cfg = setup_paths();
cd(cfg.work_dir);
u = 0.001; alpha = 0.05; df = 19;
thresh = spm_invTcdf(1 - u, df);
paper = struct('m163', struct('con', 'KL_structures - KL_weights', 'k', 211), ...
               'm162', struct('con', 'KL_clusters - PEs', 'k', 195));
rsa_dir = fullfile(cfg.work_dir, 'rdms', 'M1M2M1_4mm');
for model = [163 162]
    c = load(fullfile(cfg.glm_dir, sprintf('model%d', model), 'contrasts.mat'));
    for j = 1:numel(c.contrasts)
        d = fullfile(cfg.glm_dir, sprintf('model%d', model), sprintf('con%d', j));
        report(d, sprintf('GLM %d con%d (%s)', model, j, c.contrasts{j}));
    end
end
if exist(fullfile(rsa_dir, 'SPM.mat'), 'file'); report(rsa_dir, 'RSA t-map (SPM.mat copied from GLM 163 con1)'); end
fprintf('\npaper: Table 3 (GLM 163 %s) 211; Table 4 (GLM 162 %s) 195; Table 5 (RSA) 253\n', ...
    paper.m163.con, paper.m162.con);

    function report(d, label)
        L = load(fullfile(d, 'SPM.mat'));
        x = L.SPM.xVol;
        k = kcrit(x.R, x.FWHM);
        t = dir(fullfile(d, 'spmT_0001.nii')); if isempty(t); t = dir(fullfile(d, 'searchlight_tmap*.nii')); end
        obs = bspm_cluster_correct(fullfile(d, t(1).name), df, '+/-', u, alpha);
        fprintf('%-58s FWHM [%4.2f %4.2f %4.2f] vox  resels %6.0f  k_crit %3d  observed min surviving cluster %s\n', ...
            label, x.FWHM, x.R(end), k, num2str(obs));
    end
    function k = kcrit(R, FWHM)
        V2R = 1 / prod(FWHM(~isinf(FWHM)));
        for k = 1:2000
            if spm_P_RF(1, k * V2R, thresh, [1 df], 'T', R, 1) <= alpha; return; end
        end
        k = Inf;
    end
end
