function diag_tab2()
% DIAG_TAB2  Why Table 2 (GLM PXPs) differs from the paper.
%   1. per-subject BICs of GLMs 163/165/162/161 (from work/results/show_figure_tab_glms.mat, written by
%      repro('figure','tab2')): log-evidence differences, per-subject winners, bms alpha/xp/bor/pxp.
%   2. which per-subject winner split reproduces the paper's PXPs (0.4009 0.0993 0.4006 0.0992), assuming
%      decisive per-subject evidence (|dLME| >> 1, as in our data) - i.e. what the original BICs must have looked like.
% Run from the repo root inside MATLAB:  addpath('pipeline/diagnostics'); diag_tab2
cfg = setup_paths();
cd(cfg.work_dir);
S = load(fullfile('results', 'show_figure_tab_glms.mat'));
names = arrayfun(@(g) sprintf('%d', g.glmodel), S.glm, 'UniformOutput', false);
bics = S.bics; lme = -0.5 * bics;
fprintf('GLMs (columns): %s\n', strjoin(names, ' '));
EXPT = context_expt(); subj = getGoodSubjects();
for i = 1:numel(S.glm)
    L = load(fullfile(EXPT.modeldir, sprintf('model%d', S.glm(i).glmodel), sprintf('subj%d', subj(1)), 'SPM.mat'));
    fprintf('model %d: N x K = %d x %d (subject %d)\n', S.glm(i).glmodel, size(L.SPM.xX.X), subj(1));
end
d = lme - max(lme, [], 2);
[~, win] = max(lme, [], 2);
fprintf('\nper-subject log-evidence relative to the best GLM (0 = winner):\n');
for s = 1:size(lme, 1)
    fprintf('subj %2d: %s   winner %s\n', subj(s), sprintf('%12.1f', d(s, :)), names{win(s)});
end
fprintf('min |dLME| between best and second-best GLM: %.1f\n', min(arrayfun(@(s) min(abs(d(s, d(s, :) < 0))), 1:size(d, 1))));
fprintf('winner counts: %s\n', sprintf('%d ', histcounts(win, 0.5:1:numel(names) + 0.5)));
rng(0);
[alpha, ~, xp, pxp, bor] = bms(lme);
fprintf('ours : alpha %s  xp %s  bor %.4f  pxp %s\n', mat2str(alpha, 4), mat2str(xp, 4), bor, mat2str(pxp, 4));
paper = [0.4009 0.0993 0.4006 0.0992];
fprintf('paper: pxp %s  -> implied bor = 4*min(pxp) = %.4f (if the two weakest GLMs have xp ~ 0)\n', mat2str(paper, 4), 4 * min(paper));
% which decisive winner split (sum 20) reproduces the paper?
n = size(lme, 1); best = [];
for a = 0:n
    for b = 0:n - a
        for c = 0:n - a - b
            k = [a b c n - a - b - c];
            w = repelem(1:4, k)';
            L = -1e3 * ones(n, 4); L(sub2ind([n 4], (1:n)', w)) = 0;
            rng(0);
            [~, ~, ~, p] = bms(L);
            best = [best; k max(abs(p - paper))]; %#ok<AGROW>
        end
    end
end
best = sortrows(best, 5);
fprintf('\ndecisive winner splits (GLM %s) closest to the paper PXPs:\n', strjoin(names, '/'));
for i = 1:8
    rng(0); w = repelem(1:4, best(i, 1:4))'; L = -1e3 * ones(n, 4); L(sub2ind([n 4], (1:n)', w)) = 0;
    [~, ~, ~, p] = bms(L);
    fprintf('  split %s  pxp %s  max|diff| %.4f\n', mat2str(best(i, 1:4)), mat2str(p, 4), best(i, 5));
end
k = histcounts(win, 0.5:1:4.5);
rng(0); w = repelem(1:4, k)'; L = -1e3 * ones(n, 4); L(sub2ind([n 4], (1:n)', w)) = 0;
[~, ~, ~, p] = bms(L);
fprintf('our split %s treated as decisive gives pxp %s\n', mat2str(k), mat2str(p, 4));
end
