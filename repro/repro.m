function repro(stage, varargin)
% REPRO  Single entry point for the CON reproduction (interactive MATLAB and compiled binary).
%
%   repro('info')                       print configuration
%   repro('status')                     which BIDS subjects are complete / preprocessed / modeled
%   repro('preprocess', '01')           SPM preprocessing of sub-01 (ccnl_fmri_preproc)
%   repro('compare_preproc','01')      compare with the legacy 2016 preprocessing (con001-013)
%   repro('behav')                      (re)build work/data/fmri.csv from BIDS events (BEHAV_SOURCE)
%   repro('check_behav')                compare BIDS-derived behavior with the original fmri.csv
%   repro('glm', 163, '01')             first-level GLM 163 for sub-01 ('all' = the 20 paper subjects)
%   repro('glm_nosmooth', 143, '01')    same on unsmoothed (wu*) data -> glmOutput_nosmooth
%   repro('group', 163)                 first-level contrasts + group t-tests (ccnl_fmri_con) for GLM 163
%   repro('bic')                        Table 2: BIC of GLMs 163/165/162/161 + Bayesian model selection
%   repro('betas', 'feedback_onset')    extract per-trial betas of GLM 143 (RSA input)
%   repro('rsa', batch)                 searchlight RSA batch (1..22), repro('rsa_show') -> t-map
%   repro('might', '01')                Searchmight LDA searchlight accuracy map for one subject
%   repro('classifier_behavior')        correlate classifier peak accuracy with behavior (Fig 6B/C)
%   repro('fit', name)                  refit a behavioral model on the pilot data (see fit_models.m)
%   repro('figure', 'fig3')             one figure/table; repro('all_figures'); repro('check')
%
% Arguments may be passed as strings (compiled binary): repro glm 163 01
% Configuration via environment variables -- see repro_config.m.

if nargin < 1; stage = 'info'; end
cfg = setup_paths();
args = varargin;
for i = 1:numel(args)   % numeric-looking strings -> numbers except subject labels (handled by callers)
    if ischar(args{i}) && ~isempty(regexp(args{i}, '^\d+$', 'once')) && i == 1 && ...
            any(strcmp(stage, {'glm', 'glm_nosmooth', 'group', 'rsa'}))
        args{i} = str2double(args{i});
    end
end
fprintf('== repro %s %s  (%s)\n', stage, strjoin(cellfun(@num2str, args, 'UniformOutput', false), ' '), datestr(now));

switch stage
    case 'info'
        disp(cfg);
        fprintf('SPM: %s\n', spm('Ver'));
        for f = {'spm_est_non_sphericity', 'cvpartition', 'load_data', 'ccnl_fmri_glm', 'repmat', 'binopdf', 'tcdf', 'nanmean', 'filtfilt'}
            fprintf('which %-24s -> %s\n', f{1}, which(f{1}));
        end
    case 'status'
        repro_status(cfg);
    case 'stage'
        bids_stage_subject(cfg, args{1});
    case 'preprocess'
        subs = subject_list(cfg, args, 'imaging');
        for i = 1:numel(subs); run_preproc(cfg, subs{i}); end
    case 'compare_preproc'
        compare_preproc(cfg, args{:});
    case 'behav'
        prepare_workdir(cfg, true);
    case 'check_behav'
        prepare_workdir(cfg);
        compare_behav(cfg);
    case 'glm'
        prepare_workdir(cfg);
        subs = subject_list(cfg, args(2:end), 'good');
        run_glm(cfg, args{1}, subs, false);
    case 'glm_nosmooth'
        prepare_workdir(cfg);
        subs = subject_list(cfg, args(2:end), 'good');
        run_glm(cfg, args{1}, subs, true);
    case 'group'
        prepare_workdir(cfg);
        run_group(cfg, args{1}, args(2:end));
    case 'bic'
        prepare_workdir(cfg);
        run_bic(cfg);
    case 'betas'
        prepare_workdir(cfg);
        run_betas(cfg, args{:});
    case 'rsa'
        prepare_workdir(cfg);
        run_rsa(cfg, args{:});
    case 'rsa_show'
        prepare_workdir(cfg);
        run_rsa_show(cfg);
    case 'might'
        prepare_workdir(cfg);
        if ~isempty(args) && strcmp(args{1}, 'prep')
            run_might(cfg, 'prep');
        else
            subs = subject_list(cfg, args, 'good');
            for i = 1:numel(subs); run_might(cfg, subs{i}); end
        end
    case 'classifier_behavior'
        prepare_workdir(cfg);
        run_classifier_behavior(cfg);
    case 'fit'
        prepare_workdir(cfg);
        fit_models(cfg, args{:});
    case 'figure'
        prepare_workdir(cfg);
        make_figure(cfg, args{1});
    case 'all_figures'
        prepare_workdir(cfg);
        make_figure(cfg, 'all');
    case 'check'
        repro_check(cfg);
    otherwise
        error('repro:stage', 'Unknown stage "%s" (see help repro)', stage);
end
fprintf('== repro %s finished (%s)\n', stage, datestr(now));
end

function subs = subject_list(cfg, args, kind)
% 'all' / empty -> all subjects of the given kind; otherwise the listed labels.
S = con_subjects();
if isempty(args) || (ischar(args{1}) && strcmp(args{1}, 'all'))
    switch kind
        case 'good'      % the paper's 20 subjects
            subs = S.good_bids;
        case 'imaging'   % every BIDS subject with complete imaging
            subs = {};
            for i = 1:numel(S.bids)
                st = bids_subject_status(cfg, S.bids{i});
                if st.complete_imaging; subs{end+1} = S.bids{i}; end %#ok<AGROW>
            end
    end
else
    subs = cellfun(@(x) num2str(x), args, 'UniformOutput', false);
    subs = cellfun(@(x) sprintf('%02d', str2double(regexprep(x, '^(sub-|con)', ''))), subs, 'UniformOutput', false);
end
end
