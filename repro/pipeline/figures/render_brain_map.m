function [f, info] = render_brain_map(spmT, opts)
% RENDER_BRAIN_MAP  Headless replacement for the bspmview "Render surface" screenshots of the paper
% (Figs 5, 6A). Same steps as bspmview with its default settings:
%   1. threshold the t-map at voxelwise p < opts.p (default .001), opts.direct ('+/-'),
%      and cluster-level FWE alpha opts.alpha (.05) -- via the original repo's bspm_extract_clusters
%      (copy of bspmview's cluster correction; needs SPM.mat + mask.nii next to the t-map);
%   2. project the surviving voxels onto the fsaverage6 inflated surface with sulcal shading
%      (bspmview's surfPlot6, 4 views: L/R lateral & medial), 'signed' colormap with white at 0.
% Returns figure handle f (invisible) and info (n clusters, extent threshold, peak t, ...).
if nargin < 2; opts = struct(); end
d = struct('p', 0.001, 'direct', '+/-', 'alpha', 0.05, 'Dis', 20, 'Num', 1, 'title', '');
fn = fieldnames(d);
for i = 1:numel(fn); if ~isfield(opts, fn{i}); opts.(fn{i}) = d.(fn{i}); end; end

[C, CI, region, extent, stat, mni] = bspm_extract_clusters(spmT, opts.p, opts.direct, opts.alpha, opts.Dis, opts.Num); %#ok<ASGLU>
V = spm_vol(spmT);
Y = spm_read_vols(V);
% bspm_extract_clusters returns one cluster-index volume per sign for '+/-' (stacked along dim 4)
keep = any(CI > 0, 4);
y = Y;
y(~keep | isnan(y)) = 0;
info.n_clusters = numel(extent);
info.extent = extent;
info.peak_t = stat;
info.peak_mni = mni;
info.region = region;
info.n_voxels = nnz(keep);
info.tmin = min(y(:)); info.tmax = max(y(:));

obj = struct();
obj.figno = 0; obj.newfig = 1;
obj.nearestneighbor = 0; obj.cmapflag = true; obj.round = false;
obj.shadingrange = [.15 .70]; obj.Nsurfs = 4;
obj.fsaverage = which('fsaverage6.mat');
if isempty(obj.fsaverage)
    obj.fsaverage = fullfile(fileparts(which('surfPlot6')), 'fsaverage6.mat');
end
obj.background = [0 0 0]; obj.figname = opts.title;
% Trilinear volume->vertex mapping (8 neighbouring voxels, weights normalised). surfPlot6's default samples
% only floor/ceil/round voxels, which leaves isolated uncoloured vertices inside 2 mm clusters (speckle).
obj.mappingfile = trilinear_mapping(obj.fsaverage, V);
obj.medialflag = 1; obj.direction = opts.direct;
obj.surface = 'inflated'; obj.shading = 'sulc';
lims = [min(y(:)) max(y(:))];
if lims(1) >= 0; lims(1) = -eps; end
if lims(2) <= 0; lims(2) = eps; end
obj.colorlims = lims;
% Sub-threshold voxels are 0 (not NaN): surfPlot6 averages 3 neighbouring voxels per vertex with nansum, and
% NaNs there produced holes/speckle inside clusters; vertices whose value is exactly 0 are left uncoloured.
m = y;
obj.input.m = m; obj.input.he = V;
obj.reverse = 0;
tiny = 1e-6;
switch opts.direct
    case '+/-'; obj.overlaythresh = [-tiny tiny];
    case '-';   obj.overlaythresh = [-tiny inf];
    otherwise;  obj.overlaythresh = tiny;
end
zero_loc = (0 - lims(1)) / (lims(2) - lims(1));
obj.colormap = colormap_signed(64, zero_loc);
obj.position = [0 0 1342 844] * 0.6;
if info.n_voxels == 0
    f = figure('Visible', 'off', 'Color', 'k', 'Position', obj.position);
    text(0.5, 0.5, 'no suprathreshold clusters', 'Color', 'w', 'HorizontalAlignment', 'center');
    axis off;
    return;
end
obj = surfPlot6(obj);
delete(obj.mappingfile);
f = obj.figno;
set(f, 'Visible', 'off', 'InvertHardcopy', 'off', 'Color', obj.background, 'UserData', 'keep_background');
% surfPlot6 derives colorbar ticks from the overlay threshold, which mislabels them here; relabel the colorbar
% (the last axes surfPlot6 creates; colormap row 1 = colorlims(1), row 255 = colorlims(2)).
ax = findobj(f, 'Type', 'axes');
cb = ax(1);
yt = [1 255]; lab = lims;
if lims(1) < -0.05 && lims(2) > 0.05   % two-sided map (one-sided maps have lims = [-eps max])
    yt = [1 1 + 254 * zero_loc 255]; lab = [lims(1) 0 lims(2)];
end
lab(abs(lab) < 0.05) = 0;
set(cb, 'YTick', yt, 'YTickLabel', arrayfun(@(x) sprintf('%g', round(x, 1)), lab, 'UniformOutput', false), 'TickLabelInterpreter', 'none');
end

function f = trilinear_mapping(fsavg, V)
T = load(fsavg);
f = [tempname '_map.mat'];
MP = struct();
for h = {'l', 'r'}
    xyz = T.T.map.([h{1} 'MNI']);
    v = [xyz ones(size(xyz, 1), 1)] / V.mat';   % voxel coordinates (1-based)
    v = v(:, 1:3);
    v0 = floor(v); d = v - v0;
    idx = zeros(size(v, 1), 8); w = zeros(size(v, 1), 8); k = 0;
    for dx = 0:1
        for dy = 0:1
            for dz = 0:1
                k = k + 1;
                c = min(max(v0 + [dx dy dz], 1), V.dim(1:3));
                idx(:, k) = sub2ind(V.dim(1:3), c(:, 1), c(:, 2), c(:, 3));
                w(:, k) = (dx * d(:, 1) + (1 - dx) * (1 - d(:, 1))) .* ...
                          (dy * d(:, 2) + (1 - dy) * (1 - d(:, 2))) .* ...
                          (dz * d(:, 3) + (1 - dz) * (1 - d(:, 3)));
            end
        end
    end
    MP.([h{1} 'Voxels']) = idx; MP.([h{1} 'Weights']) = w;
end
save(f, 'MP');
end
