function deface_summary(main_deriv, test_deriv, ctrl_deriv, out_dir)
% DEFACE_SUMMARY  Deface isolation test for Table 2 (and the preprocessing it rests on).
% Compares, for the paper's 20 subjects, the per-subject BIC winners of GLMs 163/165/162/161 from
%   (a) ours      : BIDS data with the published, pydeface'd T1w           (main_deriv/work/results)
%   (b) undefaced : identical pipeline, T1w re-converted from DICOM without pydeface (test_deriv/work/results)
%   (c) legacy    : the authors' 2016 preprocessed images, same GLM/BIC code (main_deriv/diag_tab2_legacy;
%                   paper subjects 1 2 4 6 10 11 12 only)
% and quantifies how much the T1 change moves the preprocessing (per subject):
%   - displacement (mm) between the two pipelines' MNI -> native-EPI mappings (deformation y_struct.nii composed
%     with the coregistered mean-EPI header), inside the group mask: mean / 95th pct / max
%   - correlation of the normalised mean EPI (wmeanurun001.nii) inside the group mask
% ctrl_deriv (optional): defaced re-run of some subjects with the same binary as (b) -> must equal (a).
% Writes <out_dir>/winners.tsv, preproc_shift.tsv and prints a summary (PXP via mfit bms).
% Run from the repo root:  setup_paths; addpath('pipeline/diagnostics/deface_test'); deface_summary(...)
if nargin < 3; ctrl_deriv = ''; end
if nargin < 4; out_dir = fileparts(mfilename('fullpath')); end
S = con_subjects();
good = S.good_idx; labels = S.bids(good);
models = [163 165 162 161];
A = load(fullfile(main_deriv, 'work', 'results', 'show_figure_tab_glms.mat'), 'bics');
B = load(fullfile(test_deriv, 'work', 'results', 'show_figure_tab_glms.mat'), 'bics');
la = -0.5 * A.bics; lb = -0.5 * B.bics;
lc = nan(numel(good), 4);
for s = 1:numel(good)
    for m = 1:4
        f = fullfile(main_deriv, 'diag_tab2_legacy', sprintf('bic_m%d_s%d.mat', models(m), good(s)));
        if exist(f, 'file'); L = load(f); lc(s, m) = -0.5 * L.bic; end
    end
end
[~, wa] = max(la, [], 2); [~, wb] = max(lb, [], 2); [~, wc] = max(lc, [], 2); wc(all(isnan(lc), 2)) = 0;
fid = fopen(fullfile(out_dir, 'winners.tsv'), 'w');
fprintf(fid, 'subj_idx\tbids\twinner_defaced\twinner_undefaced\twinner_legacy2016\tdLME_defaced(163,165,162,161)\tdLME_undefaced\tdLME_legacy\n');
fprintf('\n%-5s %-4s | %-8s %-9s %-7s | %-40s | %-40s\n', 'idx', 'sub', 'defaced', 'undefaced', 'legacy', ...
    'dLME defaced (163 165 162 161)', 'dLME undefaced');
for s = 1:numel(good)
    lw = '-'; if wc(s) > 0; lw = sprintf('%d', models(wc(s))); end
    da = la(s, :) - max(la(s, :)); db = lb(s, :) - max(lb(s, :)); dc = lc(s, :) - max(lc(s, :));
    fprintf('%-5d %-4s | %-8d %-9d %-7s | %-40s | %-40s\n', good(s), labels{s}, models(wa(s)), models(wb(s)), lw, ...
        sprintf('%9.0f', da), sprintf('%9.0f', db));
    fprintf(fid, '%d\t%s\t%d\t%d\t%s\t%s\t%s\t%s\n', good(s), labels{s}, models(wa(s)), models(wb(s)), lw, ...
        mat2str(round(da)), mat2str(round(db)), mat2str(round(dc)));
end
fclose(fid);
cnt = @(w) arrayfun(@(k) sum(w == k), 1:4);
fprintf('\nwinner counts (163/165/162/161): defaced %s | undefaced %s | paper 8 2 8 2\n', mat2str(cnt(wa)), mat2str(cnt(wb)));
leg = wc > 0;
fprintf('legacy subjects (%d): defaced = legacy in %d, undefaced = legacy in %d, defaced = undefaced in %d\n', ...
    sum(leg), sum(wa(leg) == wc(leg)), sum(wb(leg) == wc(leg)), sum(wa(leg) == wb(leg)));
fprintf('all 20: defaced = undefaced winner in %d\n', sum(wa == wb));
rng(0); [~, ~, ~, pa] = bms(la); rng(0); [~, ~, ~, pb] = bms(lb);
fprintf('PXP defaced   %s\nPXP undefaced %s\nPXP paper     [0.4009 0.0993 0.4006 0.0992]\n', mat2str(pa, 4), mat2str(pb, 4));
dl = lb - la; dl = dl - dl(:, 1);   % change in log-evidence relative to GLM 163
fprintf('|change in dLME vs GLM 163| from defacing: median %.0f, max %.0f (between-GLM gaps: median %.0f)\n', ...
    median(abs(dl(:, 2:4)), 'all'), max(abs(dl(:, 2:4)), [], 'all'), median(abs(la(:, 2:4) - la(:, 1)), 'all'));

% ---- preprocessing shift ----
maskf = fullfile(main_deriv, 'work', 'masks', 'mask.nii');
Vm = spm_vol(maskf); M = spm_read_vols(Vm) > 0;
[i, j, k] = ind2sub(size(M), find(M)); xyz = Vm.mat * [i j k ones(numel(i), 1)]';
fid = fopen(fullfile(out_dir, 'preproc_shift.tsv'), 'w');
fprintf(fid, 'bids\tshift_mean_mm\tshift_p95_mm\tshift_max_mm\twmeanEPI_r\n');
fprintf('\n%-4s  shift mean/p95/max (mm)   r(wmean EPI)\n', 'sub');
for s = 1:numel(good)
    pa_ = fullfile(main_deriv, 'preproc', ['sub-' labels{s}]); pb_ = fullfile(test_deriv, 'preproc', ['sub-' labels{s}]);
    if ~exist(fullfile(pb_, 'PREPROC_DONE'), 'file'); continue; end
    d = epi_shift(pa_, pb_, xyz);
    r = corr_in(fullfile(pa_, 'wmeanurun001.nii'), fullfile(pb_, 'wmeanurun001.nii'), xyz);
    fprintf('%-4s  %6.2f %6.2f %6.2f            %.4f\n', labels{s}, mean(d), prctile(d, 95), max(d), r);
    fprintf(fid, '%s\t%.3f\t%.3f\t%.3f\t%.5f\n', labels{s}, mean(d), prctile(d, 95), max(d), r);
end
fclose(fid);
if ~isempty(ctrl_deriv)
    c = dir(fullfile(ctrl_deriv, 'preproc', 'sub-*', 'PREPROC_DONE'));
    for i = 1:numel(c)
        sub = regexprep(c(i).folder, '.*(sub-\d+)$', '$1');
        d = epi_shift(fullfile(main_deriv, 'preproc', sub), c(i).folder, xyz);
        a = spm_read_vols(spm_vol(fullfile(main_deriv, 'preproc', sub, 'swurun001.nii')));
        b = spm_read_vols(spm_vol(fullfile(c(i).folder, 'swurun001.nii')));
        fprintf('control %s (defaced T1, same binary as undefaced run): max shift %.4f mm, max |swurun001 diff| %g\n', ...
            sub, max(d), max(abs(a(:) - b(:))));
    end
end
end

function d = epi_shift(da, db, xyz)
% MNI point -> struct world (y_struct) -> native mean-EPI voxel (coregistered header); compare the two pipelines in mm
va = map(da, xyz); vb = map(db, xyz);
V = spm_vol(fullfile(da, 'meanurun001.nii')); vs = sqrt(sum(V.mat(1:3, 1:3).^2));
d = sqrt(sum((diag(vs) * (va - vb)).^2, 1))';
end

function v = map(dd, xyz)
N = nifti(fullfile(dd, 'y_struct.nii'));   % 5-D (x,y,z,1,3): spm_vol returns a single handle
vy = N.mat \ xyz;
w = zeros(3, size(xyz, 2));
for c = 1:3
    Yc = double(N.dat(:, :, :, 1, c));
    w(c, :) = spm_sample_vol(Yc, vy(1, :), vy(2, :), vy(3, :), 1);
end
V = spm_vol(fullfile(dd, 'meanurun001.nii'));
v = V.mat \ [w; ones(1, size(w, 2))]; v = v(1:3, :);
end

function r = corr_in(fa, fb, xyz)
Va = spm_vol(fa); Vb = spm_vol(fb);
va = Va.mat \ xyz; vb = Vb.mat \ xyz;
a = spm_sample_vol(Va, va(1, :), va(2, :), va(3, :), 0); b = spm_sample_vol(Vb, vb(1, :), vb(2, :), vb(3, :), 0);
r = corr(a(:), b(:));
end
