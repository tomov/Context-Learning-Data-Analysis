function report = compare_behav(cfg, glm_subjects)
% COMPARE_BEHAV  Verify that behavior rebuilt from BIDS events equals the original data/fmri.csv,
% both at the level of load_data() fields and at the level of the GLM regressors (multi structures
% from context_create_multi) for the paper's GLMs.
%   glm_subjects: BIDS labels for which to compare multi structures of GLMs 143/161/162/163/165
%                 (default: all good subjects present in BIDS; GLM 163 for all, the others for the first)
% Writes <DERIV_DIR>/work/behav_comparison.txt and returns a struct.

S = con_subjects();
orig = fullfile(cfg.code_dir, 'data', 'fmri.csv');
w = cfg.work_dir;
tmpdir = fullfile(cfg.deriv_dir, 'work_behavcheck');
if ~exist(fullfile(tmpdir, 'data'), 'dir'); mkdir(fullfile(tmpdir, 'data')); end
gen = fullfile(tmpdir, 'data', 'fmri_from_bids.csv');
info = bids_to_fmri_csv(cfg, gen, 'bids+csv');

% (good-subject indices only restrict data.which_rows / the drop assertion; all rows are compared)
[A, ma] = load_data(orig, true, S.good_idx);
[B, mb] = load_data(gen, true, S.good_idx);
assert(isequal(ma.allSubjects, mb.allSubjects), 'participant lists differ');
rows = ismember(A.participant, info.from_bids);
assert(isequal(rows, ismember(B.participant, info.from_bids)), 'row layout differs');
fprintf('Comparing %d rows of %d BIDS subjects: %s\n', sum(rows), numel(info.from_bids), strjoin(info.from_bids, ' '));

lines = {};
report.ok = true;
exact = {'drop', 'participant', 'session', 'mriMode', 'isPractice', 'runFilename', 'contextRole', 'contextId', 'cueId', ...
    'sick', 'corrAns', 'restaurant', 'food', 'isTrain', 'runId', 'trialId', 'chose_sick', 'timeout', 'no_response', ...
    'outcome', 'isTest', 'newTrialId'};
for i = 1:numel(exact)
    f = exact{i};
    ok = isequal(A.(f)(rows), B.(f)(rows));
    report.ok = report.ok && ok;
    lines{end+1} = sprintf('%-22s %s', f, tf(ok)); %#ok<AGROW>
end
ok = isequal(A.response.keys(rows), B.response.keys(rows));
report.ok = report.ok && ok;
lines{end+1} = sprintf('%-22s %s', 'response.keys', tf(ok));
% response.corr is defined for training trials only (load_data doc); every use in the paper analyses
% restricts it to training trials. On test trials the BIDS 'correct' column is n/a, so it is compared there
% for information only (the original has one quirky test-trial timeout coded corr=1: con001 run 6 test trial 4).
trr = rows & A.isTrain;
ok = isequal(A.response.corr(trr), B.response.corr(trr));
report.ok = report.ok && ok;
lines{end+1} = sprintf('%-22s %s (training trials)', 'response.corr', tf(ok));
ter = find(rows & ~A.isTrain & A.response.corr ~= B.response.corr);
det = '';
for k = ter(:)'
    det = [det sprintf(' [%s run %d test trial %d]', A.participant{k}, A.runId(k), A.trialId(k))]; %#ok<AGROW>
end
lines{end+1} = sprintf('%-22s %d test-trial rows differ (informational; unused by the analyses)%s', 'response.corr', numel(ter), det);
d = abs(A.response.rt(rows) - B.response.rt(rows));
d(isnan(A.response.rt(rows)) & isnan(B.response.rt(rows))) = 0;
ok = max(d) <= 5.001e-5; report.ok = report.ok && ok;
lines{end+1} = sprintf('%-22s %s (max |diff| = %.2g s)', 'response.rt', tf(ok), max(d));
num = @(c) cellfun(@(x) str2double_empty(x), c);
for f = {'actualChoiceOnset', 'actualChoiceOffset'}
    a = num(A.(f{1})(rows)); b = num(B.(f{1})(rows));
    same_missing = isequal(isnan(a), isnan(b));
    dd = abs(a - b); dd(isnan(dd)) = 0;
    ok = same_missing && max(dd) <= 5.001e-5; report.ok = report.ok && ok;
    lines{end+1} = sprintf('%-22s %s (max |diff| = %.2g s, same missing: %d)', f{1}, tf(ok), max(dd), same_missing); %#ok<AGROW>
end
tr = rows & A.isTrain;
a = num(A.actualFeedbackOnset(tr)); b = num(B.actualFeedbackOnset(tr));
dd = abs(a - b);
ok = ~any(isnan(dd)) && max(dd) <= 5.001e-5; report.ok = report.ok && ok;
lines{end+1} = sprintf('%-22s %s (training trials; max |diff| = %.2g s)', 'actualFeedbackOnset', tf(ok), max(dd));
lines{end+1} = 'Not recoverable from BIDS (unused by the paper analyses): trialStartWallTime, actualIsi*, actualFeedbackOffset, actualIti*, itiDriftAdjustment, stimOnset/Offset, itiDuration/Offset, test-trial feedback times.';

% ---- GLM regressors ----
if nargin < 2 || isempty(glm_subjects)
    good = S.good_bids(ismember(S.con(S.good_idx), info.from_bids));
else
    good = glm_subjects;
end
refdir = fullfile(cfg.deriv_dir, 'work_csvref');
mk_alt_workdir(cfg, refdir, orig);
bidsdir = fullfile(cfg.deriv_dir, 'work_bidsref');
mk_alt_workdir(cfg, bidsdir, gen);
maxdiff = 0; nmulti = 0; ok_all = true;
old = pwd;
for si = 1:numel(good)
    [idx, label] = con_subj_index(good{si});
    if si == 1; models = [163 165 162 161 143]; else; models = 163; end
    for m = models
        for r = 1:S.nRuns(idx)
            cd(refdir);  [~, ma1] = evalc('context_create_multi(m, idx, r)');
            cd(bidsdir); [~, mb1] = evalc('context_create_multi(m, idx, r)');
            [same, md] = compare_multi(ma1, mb1);
            ok_all = ok_all && same; maxdiff = max(maxdiff, md); nmulti = nmulti + 1;
            if ~same; lines{end+1} = sprintf('MISMATCH GLM %d sub-%s run %d', m, label, r); end %#ok<AGROW>
        end
    end
end
cd(old);
report.ok = report.ok && ok_all;
lines{end+1} = sprintf('GLM multi structures: %d compared (GLMs 163/165/162/161/143 for sub-%s; 163 for %d subjects): %s; max onset |diff| = %.2g s; parametric modulators identical: %s', ...
    nmulti, good{1}, numel(good), tf(ok_all), maxdiff, tf(ok_all));
lines{end+1} = sprintf('OVERALL: %s', tf(report.ok));
txt = strjoin(lines, newline);
fprintf('%s\n', txt);
fid = fopen(fullfile(cfg.work_dir, 'behav_comparison.txt'), 'w'); fprintf(fid, '%s\n', txt); fclose(fid);
report.text = txt;
cd(w);
end

function s = tf(ok)
if ok; s = 'IDENTICAL/OK'; else; s = 'DIFFERENT'; end
end

function x = str2double_empty(s)
if isempty(s); x = NaN; else; x = str2double(s); end
end

function mk_alt_workdir(cfg, d, csv)
if ~exist(fullfile(d, 'data'), 'dir'); mkdir(fullfile(d, 'data')); end
copyfile(csv, fullfile(d, 'data', 'fmri.csv'));
copyfile(fullfile(cfg.code_dir, 'data', 'pilot.csv'), fullfile(d, 'data', 'pilot.csv'));
if ~exist(fullfile(d, 'results'), 'dir')
    mkdir(fullfile(d, 'results'));
    copyfile(fullfile(cfg.artifact_dir, 'results', '*.mat'), fullfile(d, 'results'));
end
end

function [same, md] = compare_multi(a, b)
% names / durations / pmod names identical; onsets within 0.1 ms; pmod params identical
same = isequal(a.names, b.names) && isequal(a.durations, b.durations);
md = 0;
for k = 1:numel(a.onsets)
    if numel(a.onsets{k}) ~= numel(b.onsets{k}); same = false; continue; end
    md = max(md, max(abs(a.onsets{k}(:) - b.onsets{k}(:))));
end
same = same && md <= 5.001e-5;
if isfield(a, 'pmod') || isfield(b, 'pmod')
    same = same && isfield(a, 'pmod') && isfield(b, 'pmod') && numel(a.pmod) == numel(b.pmod);
    if same
        for k = 1:numel(a.pmod)
            same = same && isequal(a.pmod(k).name, b.pmod(k).name) && isequal(a.pmod(k).poly, b.pmod(k).poly);
            for j = 1:numel(a.pmod(k).param)
                same = same && isequal(a.pmod(k).param{j}, b.pmod(k).param{j});
            end
        end
    end
end
if isfield(a, 'orth'); same = same && isfield(b, 'orth') && isequal(a.orth, b.orth); end
end
