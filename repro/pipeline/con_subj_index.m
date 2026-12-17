function [idx, label] = con_subj_index(s)
% CON_SUBJ_INDEX  Map a subject identifier to the original EXPT index and BIDS label.
%   s can be: 1 / '01' / 'sub-01' / 'con001'  (all refer to BIDS sub-01 = con001 = EXPT index 1)
%   NOTE: numeric input is interpreted as the BIDS/original subject NUMBER, not the EXPT index.
S = con_subjects();
if isnumeric(s)
    n = s;
else
    s = char(s);
    s = regexprep(s, '^(sub-|con)', '');
    n = str2double(s);
end
idx = find(S.num == n);
if isempty(idx)
    error('repro:subject', 'Unknown CON subject "%s" (valid: %s)', num2str(n), strjoin(S.bids, ' '));
end
label = S.bids{idx};
end
