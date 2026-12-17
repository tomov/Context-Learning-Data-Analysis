function S = con_subjects()
% CON_SUBJECTS  Fixed subject table of the CON study (Tomov, Dorfman & Gershman 2018).
%
% The 25 participants in the original data/fmri.csv, in the order used by the
% original EXPT (context_getSubjectsDirsAndRuns.m). The EXPT subject index
% (glmOutput/modelN/subjK) is the position in this list -- NOT the BIDS label.
% BIDS label = original subject number (con005 -> sub-05).
%
% S.good_idx = original getGoodSubjects() = the 20 subjects analyzed in the paper
% (excluded: con003, con009 -- incomplete runs; con005, con007, con008 -- motion).

S.num = [1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 17 18 21 22 23 24 25 26 27 28];
S.con = arrayfun(@(n) sprintf('con%03d', n), S.num, 'UniformOutput', false);
S.bids = arrayfun(@(n) sprintf('%02d', n), S.num, 'UniformOutput', false);
S.nRuns = [9 9 5 9 9 9 9 9 6 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9];
S.good_idx = [1 2 4 6 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25];
S.good_bids = S.bids(S.good_idx);
end
