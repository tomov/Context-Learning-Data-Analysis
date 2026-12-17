function R = compare_preproc(cfg, label, legacy_root)
% COMPARE_PREPROC  Compare our SPM preprocessing of one subject with the legacy (2016) preprocessing
% of the original analysis (only con001-013 survive, in the lab's archive <LEGACY_DIR>/<date>_con00N/preproc; not public).
% Writes preproc/sub-XX/compare_legacy.txt. Metrics: raw input identity (BIDS vs legacy run00N.nii), motion
% parameters, and voxelwise correlation / relative RMS difference of mean.nii, wBrain/Brain and swurun00N.
if nargin < 3 || isempty(legacy_root)
    legacy_root = getenv('LEGACY_DIR');
    if isempty(legacy_root); error('compare_preproc: set LEGACY_DIR to the legacy subjects directory'); end
end
[idx, label] = con_subj_index(label);
S = con_subjects();
if exist(fullfile(legacy_root, ['sub-' label]), 'dir')
    L = fullfile(legacy_root, ['sub-' label]);   % another run of this pipeline (e.g. compiled vs interactive)
else
    d = dir(legacy_root);
    d = d(~cellfun('isempty', regexpi({d.name}, sprintf('_con_?%03d$', S.num(idx)), 'once')));
    assert(~isempty(d), 'no legacy dir for con%03d under %s', S.num(idx), legacy_root);
    L = fullfile(legacy_root, d(1).name, 'preproc');
end
N = fullfile(cfg.preproc_dir, ['sub-' label]);
lines = {sprintf('sub-%s vs legacy %s', label, L)};
nr = S.nRuns(idx);
for r = 1:nr
    f = sprintf('run%03d.nii', r);
    if exist(fullfile(N, f), 'file') && exist(fullfile(L, f), 'file')
        % raw data via nifti (run00N.mat from realign holds per-volume orientations; ignore it here)
        na = nifti(fullfile(N, f)); nb = nifti(fullfile(L, f));
        a = double(na.dat(:, :, :, :)); b = double(nb.dat(:, :, :, :));
        if isequal(size(a), size(b)); dmax = max(abs(a(:) - b(:))); else; dmax = NaN; end
        lines{end+1} = sprintf('raw %s: size %s vs %s, max|data diff| %g, max|header mat diff| %.3g', f, mat2str(size(a)), ...
            mat2str(size(b)), dmax, max(abs(na.mat(:) - nb.mat(:)))); %#ok<AGROW>
    end
    pa = load(fullfile(N, sprintf('rp_run%03d.txt', r))); pb = load(fullfile(L, sprintf('rp_run%03d.txt', r)));
    lines{end+1} = sprintf('rp_run%03d: max|diff| trans %.2e mm, rot %.2e rad', r, max(max(abs(pa(:,1:3) - pb(:,1:3)))), ...
        max(max(abs(pa(:,4:6) - pb(:,4:6))))); %#ok<AGROW>
end
nm = nifti(fullfile(L, 'mean.nii')); mask = double(nm.dat(:, :, :)) > 0;
for f = [{'mean.nii', 'wBrain.nii', 'Brain.nii', 'meanurun001.nii'}, arrayfun(@(r) sprintf('swurun%03d.nii', r), 1:nr, 'UniformOutput', false)]
    fa = fullfile(N, f{1}); fb = fullfile(L, f{1});
    if ~exist(fa, 'file') || ~exist(fb, 'file'); lines{end+1} = sprintf('%s: missing', f{1}); continue; end %#ok<AGROW>
    na = nifti(fa); nb = nifti(fb);
    a = double(na.dat(:, :, :, :)); b = double(nb.dat(:, :, :, :));
    if ~isequal(size(a), size(b)); lines{end+1} = sprintf('%s: size differs', f{1}); continue; end %#ok<AGROW>
    if ndims(a) == 4
        a = reshape(a, [], size(a, 4)); b = reshape(b, [], size(b, 4));
        m = mask(:) & all(isfinite(a), 2) & all(isfinite(b), 2);
        a = a(m, :); b = b(m, :);
        rt = sum(zscore(a, 0, 2) .* zscore(b, 0, 2), 2) / (size(a, 2) - 1);
        lines{end+1} = sprintf('%s: corr of voxel means %.6f; median voxel time-series corr %.6f (5th pct %.4f); rel RMS diff %.2e', ...
            f{1}, corr(mean(a, 2), mean(b, 2)), median(rt, 'omitnan'), prctile(rt, 5), rms(a(:) - b(:)) / rms(b(:))); %#ok<AGROW>
    else
        m = isfinite(a) & isfinite(b) & (a ~= 0 | b ~= 0);
        lines{end+1} = sprintf('%s: corr %.6f; rel RMS diff %.2e; max|diff| %g', f{1}, corr(a(m), b(m)), ...
            rms(a(m) - b(m)) / rms(b(m)), max(abs(a(m) - b(m)))); %#ok<AGROW>
    end
end
R = strjoin(lines, newline);
fprintf('%s\n', R);
[~, tag] = fileparts(fileparts(L)); fid = fopen(fullfile(N, ['compare_' tag '.txt']), 'w'); fprintf(fid, '%s\n', R); fclose(fid);
end
