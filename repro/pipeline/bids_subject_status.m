function st = bids_subject_status(cfg, label, min_age_min)
% BIDS_SUBJECT_STATUS  Is a BIDS subject folder complete enough to preprocess / model?
%   st.complete_imaging : T1w + all expected BOLD runs (+json sidecars) present and not being written
%   st.complete_events  : all expected *_events.tsv present
%   st.nruns            : number of BOLD runs found
%   st.reason           : text explanation if incomplete
if nargin < 3; min_age_min = 10; end
S = con_subjects();
[idx, label] = con_subj_index(label);
sub = ['sub-' label];
d = fullfile(cfg.bids_dir, sub);
st.label = label; st.idx = idx; st.dir = d;
st.complete_imaging = false; st.complete_events = false; st.nruns = 0; st.reason = '';
if ~exist(d, 'dir'); st.reason = 'missing subject folder'; return; end
t1 = fullfile(d, 'anat', [sub '_T1w.nii.gz']);
if ~exist(t1, 'file'); st.reason = 'missing T1w'; return; end
expected = S.nRuns(idx);
nb = 0; ne = 0; newest = 0;
files = {t1};
for r = 1:expected
    base = fullfile(d, 'func', sprintf('%s_task-contextlearning_run-%02d', sub, r));
    if exist([base '_bold.nii.gz'], 'file') && exist([base '_bold.json'], 'file')
        nb = nb + 1; files{end+1} = [base '_bold.nii.gz']; %#ok<AGROW>
    end
    if exist([base '_events.tsv'], 'file'); ne = ne + 1; files{end+1} = [base '_events.tsv']; end %#ok<AGROW>
end
for i = 1:numel(files)
    f = dir(files{i}); newest = max(newest, f.datenum);
end
st.nruns = nb;
recent = (now - newest) * 24 * 60 < min_age_min;
st.complete_imaging = nb == expected && ~recent;
st.complete_events = ne == expected && ~recent;
if nb < expected
    st.reason = sprintf('%d/%d BOLD runs', nb, expected);
elseif ne < expected
    st.reason = sprintf('%d/%d events files', ne, expected);
elseif recent
    st.reason = sprintf('files modified < %d min ago (conversion in progress?)', min_age_min);
end
end
