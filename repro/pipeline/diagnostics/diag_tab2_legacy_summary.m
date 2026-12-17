function diag_tab2_legacy_summary()
% DIAG_TAB2_LEGACY_SUMMARY  Per-subject Table 2 GLM winners on the original 2016 preprocessed images
% (diag_tab2_legacy) vs on our re-preprocessed BIDS data (work/results/show_figure_tab_glms.mat), for the paper
% subjects that survive in the lab archive (1 2 4 6 10 11 12 13).
cfg = setup_paths();
cd(cfg.work_dir);
models = [163 165 162 161];
D = fullfile(cfg.deriv_dir, 'diag_tab2_legacy');
S = load(fullfile('results', 'show_figure_tab_glms.mat'));
good = getGoodSubjects();
subs = [1 2 4 6 10 11 12 13];
fprintf('%-6s %-44s %-8s | %-44s %-8s\n', 'subj', 'legacy dLME (163 165 162 161)', 'winner', 'ours dLME', 'winner');
same = 0; n = 0;
for s = subs
    b = nan(1, 4);
    for m = 1:4
        f = fullfile(D, sprintf('bic_m%d_s%d.mat', models(m), s));
        if exist(f, 'file'); L = load(f); b(m) = L.bic; end
    end
    lme = -0.5 * b; [~, wl] = max(lme);
    lo = -0.5 * S.bics(good == s, :); [~, wo] = max(lo);
    if all(isnan(b)); fprintf('%-6d (legacy preprocessing incomplete in the archive)\n', s); continue; end
    same = same + (wl == wo); n = n + 1;
    fprintf('%-6d %-44s %-8d | %-44s %-8d\n', s, sprintf('%10.0f ', lme - max(lme)), models(wl), ...
        sprintf('%10.0f ', lo - max(lo)), models(wo));
end
fprintf('same winner in %d of %d subjects\n', same, n);
end
