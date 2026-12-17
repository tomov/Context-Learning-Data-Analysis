function out = fit_models(cfg, name)
% FIT_MODELS  Refit a behavioral model on the pilot data (fixed effects, 25 random starts, mfit/fmincon)
% with the original fit_params.m, writing to work/results/refit/ (cached published fits in work/results/
% are never overwritten), and compare with the published parameters.
%   name: 'M1M2M1' (causal structure learning; used by Figs 3/4/6, GLMs 163/165)
%         'simple_collins' (RL clustering; GLMs 161/162)   'flat_collins' (simple RL; GLM 161)
%         'q_learning_2' (RL + generalization)              'separate' (single-structure M1/M2/M3, Table 1)
%         'all'
% Commands are those of fit.sh; for 'flat_collins', 'q_learning_2' and 'separate' the exact command was
% not recorded and is inferred from the cached result files (nparams) -- see README "Known discrepancies".
if nargin < 2 || isempty(name); name = 'all'; end
specs = struct( ...
    'name',   {'M1M2M1', 'simple_collins', 'flat_collins', 'q_learning_2', 'separate'}, ...
    'which',  {{[1 1 0 1 0]}, {'simple_collins'}, {'flat_collins'}, {'Q_learning'}, {[1 0 0 0 0], [0 1 0 0 0], [0 0 0 1 0]}}, ...
    'file',   {'fit_params_results_M1M2M1_25nstarts_tau_w0.mat', 'fit_params_results_simple_collins_25nstarts_0-10alpha_Q0.mat', ...
               'fit_params_results_flat_collins_25nstarts_Q0.mat', 'fit_params_results_q_learning_2_25nstarts.mat', ...
               'fit_params_results_M1M2M1_separate_25nstarts_tau_w0.mat'}, ...
    'nparams', {4, 4, 3, 3, 4});
if ~strcmp(name, 'all'); specs = specs(strcmp({specs.name}, name)); end
if isempty(specs); error('repro:fit', 'unknown model %s', name); end
outdir = fullfile('results', 'refit');
if ~exist(outdir, 'dir'); mkdir(outdir); end
for i = 1:numel(specs)
    f = fullfile(outdir, specs(i).file);
    rng default;
    fit_params(0, 1, specs(i).which, 25, f, specs(i).nparams);
    new = load(f);
    out(i).name = specs(i).name; %#ok<AGROW>
    out(i).refit = arrayfun(@(r) r.x, new.results, 'UniformOutput', false);
    pub = fullfile('results', specs(i).file);
    if exist(pub, 'file')
        old = load(pub);
        out(i).published = arrayfun(@(r) r.x, old.results, 'UniformOutput', false);
    elseif strcmp(specs(i).name, 'separate')
        % the original separate-structure fit file is not in the repository: make the refit available to
        % show_figure('tab:models') with TAB_MODELS=recompute (README, Known discrepancies)
        copyfile(f, pub);
        c = load(fullfile('results', 'show_figure_tab_models.mat'), 'models');
        sel = ismember({c.models.name}, {'M1', 'M2', 'M3'});
        out(i).published = {c.models(sel).params};
    end
    fprintf('%s: refit %s | published %s\n', specs(i).name, mat2str(cell2mat(out(i).refit), 4), mat2str(cell2mat(out(i).published), 4));
end
fid = fopen(fullfile(outdir, sprintf('refit_vs_published_%s.json', name)), 'w');
fprintf(fid, '%s\n', jsonencode(out, 'PrettyPrint', true)); fclose(fid);
end
