function info = bids_to_fmri_csv(cfg, out_csv, mode)
% BIDS_TO_FMRI_CSV  Rebuild the original-format behavioral file data/fmri.csv from BIDS *_events.tsv.
%
% The original analysis code reads all behavior through load_data('data/fmri.csv', ...). To run that
% code unchanged on OpenNeuro data, we regenerate fmri.csv (34 columns, one row per trial, same row
% order: participants sorted, runs 1..9, training trials 1..20 then test trials 1..4) from BIDS.
%
% Column mapping (BIDS events.tsv -> fmri.csv):
%   dropped -> drop; context_role -> contextRole; context_id/cue_id -> contextId/cueId; sick -> isSick;
%   correct_button -> corrButton ('None' on test trials); response -> response.keys ('None' = timeout);
%   response_time -> response.rt; correct -> response.corr; restaurant, food; phase -> isTrain;
%   run -> roundId; trial -> trialId;
%   onset of choice_* event -> actualChoiceOnset;  onset of 'response' event -> actualChoiceOffset
%   (empty on timeouts, as in the original); onset of 'feedback' event -> actualFeedbackOnset.
% Columns not recoverable from BIDS (wall-clock start time, ISI/ITI timestamps, planned onsets) are
% written as 'NaN'; none of them is used by any analysis in the paper (see compare_behav.m).
% BIDS onsets are rounded to 0.1 ms, so onsets differ from the original by <= 5e-5 s.
%
% mode: 'bids'     -- every subject must have complete BIDS events (error otherwise)
%       'bids+csv' -- subjects missing from BIDS are copied verbatim from the original csv (testing)
%
% Returns info.from_bids / info.from_csv (lists of participant ids).

if nargin < 3; mode = 'bids'; end
S = con_subjects();
orig_csv = fullfile(cfg.code_dir, 'data', 'fmri.csv');
orig_lines = strsplit(fileread(orig_csv), {'\r\n', '\n'}, 'CollapseDelimiters', false);
header = orig_lines{1};
orig_lines = orig_lines(2:end);
orig_lines = orig_lines(~cellfun(@isempty, orig_lines));
orig_part = regexp(orig_lines, '^[^,]*,([^,]*),', 'tokens', 'once');
orig_part = cellfun(@(t) t{1}, orig_part, 'UniformOutput', false);

out = {header};
info.from_bids = {}; info.from_csv = {};
for i = 1:numel(S.num)
    st = bids_subject_status(cfg, S.bids{i}, 0);
    if st.complete_events
        out = [out, subject_rows(cfg, S, i)]; %#ok<AGROW>
        info.from_bids{end+1} = S.con{i};
    elseif strcmp(mode, 'bids+csv')
        out = [out, orig_lines(strcmp(orig_part, S.con{i}))]; %#ok<AGROW>
        info.from_csv{end+1} = S.con{i};
    else
        error('repro:bids', ['BIDS events for sub-%s incomplete (%s). All 25 subjects are needed to rebuild fmri.csv; ' ...
            'set BEHAV_SOURCE=csv to use the original behavioral file instead.'], S.bids{i}, st.reason);
    end
end
d = fileparts(out_csv);
if ~exist(d, 'dir'); mkdir(d); end
tmp = sprintf('%s.tmp.%d.%s', out_csv, feature('getpid'), char(java.util.UUID.randomUUID().toString()));  % unique: concurrent jobs
fid = fopen(tmp, 'w');
fprintf(fid, '%s\n', out{:});
fclose(fid);
movefile(tmp, out_csv, 'f');   % atomic rename
fprintf('wrote %s: %d rows (%d subjects from BIDS, %d from original csv)\n', out_csv, numel(out) - 1, ...
    numel(info.from_bids), numel(info.from_csv));
end

function rows = subject_rows(cfg, S, i)
con = S.con{i};
sub = ['sub-' S.bids{i}];
rows = {};
for r = 1:S.nRuns(i)
    f = fullfile(cfg.bids_dir, sub, 'func', sprintf('%s_task-contextlearning_run-%02d_events.tsv', sub, r));
    T = read_tsv(f);
    phases = {'train', 'test'};
    for ph = 1:2
        isTrain = ph == 1;
        trials = unique(str2double(T.trial(strcmp(T.phase, phases{ph}))));
        for t = sort(trials(:))'
            sel = strcmp(T.phase, phases{ph}) & str2double(T.trial) == t;
            ch = find(sel & startsWith(T.trial_type, 'choice'), 1);
            rs = find(sel & strcmp(T.trial_type, 'response'), 1);
            fb = find(sel & strcmp(T.trial_type, 'feedback'), 1);
            assert(~isempty(ch), 'no choice event for %s run %d %s trial %d', sub, r, phases{ph}, t);
            v = @(col) T.(col){ch};
            corrButton = na2(v('correct_button'), 'None');
            keys = na2(v('response'), 'None');
            rt = na2(v('response_time'), '');
            corr = v('correct');
            if strcmp(corr, 'n/a'); corr = '0'; else; corr = num2str(round(str2double(corr))); end
            choiceOffset = '';
            if ~isempty(rs); choiceOffset = T.onset{rs}; end
            fbOnset = 'NaN';
            if ~isempty(fb); fbOnset = T.onset{fb}; end
            fields = {v('dropped'), con, '001', 'scan', '0', sprintf('itis/csv/%s_run%d_itis.csv', con, r - 1), ...
                v('context_role'), v('context_id'), v('cue_id'), v('sick'), corrButton, keys, rt, corr, ...
                v('restaurant'), v('food'), num2str(isTrain), num2str(r), num2str(t), 'NaN', ...
                T.onset{ch}, choiceOffset, 'NaN', 'NaN', fbOnset, 'NaN', 'NaN', 'NaN', 'NaN', 'NaN', ...
                'NaN', 'NaN', 'NaN', 'NaN'};
            assert(numel(fields) == 34);
            assert(~any(cellfun(@(x) any(x == ','), fields)), 'comma in field (%s run %d)', sub, r);
            rows{end+1} = strjoin(fields, ','); %#ok<AGROW>
        end
    end
end
end

function s = na2(s, repl)
if strcmp(s, 'n/a'); s = repl; end
end

function T = read_tsv(f)
lines = strsplit(fileread(f), {'\r\n', '\n'});
lines = lines(~cellfun(@isempty, lines));
hdr = strsplit(lines{1}, '\t');
C = cellfun(@(l) strsplit(l, '\t', 'CollapseDelimiters', false), lines(2:end), 'UniformOutput', false);
C = vertcat(C{:});
for j = 1:numel(hdr)
    T.(hdr{j}) = C(:, j);
end
end
