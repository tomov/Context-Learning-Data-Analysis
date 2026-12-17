function run_preproc(cfg, label)
% RUN_PREPROC  Preprocess one subject exactly as the original pipeline:
%   ccnl_fmri_preproc (ccnl-fmri, SPM12 r6906): realign & unwarp -> segment T1 -> coregister mean EPI
%   to skull-stripped T1 -> normalise (2 mm) -> smooth 8 mm.  No slice timing, no field maps.
% Resumable: skips if <preproc>/sub-XX/PREPROC_DONE exists; otherwise wipes the subject dir and
% starts from freshly staged BIDS copies (SPM modifies headers in place, so partial runs are not reusable).
[idx, label] = con_subj_index(label);
sub = ['sub-' label];
datadir = fullfile(cfg.preproc_dir, sub);
done = fullfile(datadir, 'PREPROC_DONE');
if exist(done, 'file')
    fprintf('%s already preprocessed (%s exists) -- skipping\n', sub, done);
    return;
end
st = bids_subject_status(cfg, label, 0);
if ~st.complete_imaging
    error('repro:incomplete', 'BIDS %s incomplete: %s', sub, st.reason);
end
t0 = tic;
bids_stage_subject(cfg, label, true);   % fresh copies

S = con_subjects();
EXPT = struct();
EXPT.subject(idx).datadir = datadir;
EXPT.subject(idx).structural = 'struct.nii';
for r = 1:S.nRuns(idx)
    EXPT.subject(idx).functional{r} = sprintf('run%03d.nii', r);
end
EXPT.TR = 2;

% ccnl_fmri_preproc writes mean.nii into pwd and then moves it into datadir -> needs a separate cwd
tmpcwd = fullfile(cfg.preproc_dir, ['.cwd_' sub]);
if exist(tmpcwd, 'dir'); rmdir(tmpcwd, 's'); end
mkdir(tmpcwd);
olddir = cd(tmpcwd);
cleanup = onCleanup(@() cd(olddir));
ccnl_fmri_preproc(EXPT, idx);
cd(olddir);
rmdir(tmpcwd, 's');

% sanity: expected outputs
need = {'wBrain.nii', 'mean.nii'};
for r = 1:S.nRuns(idx)
    need = [need, {sprintf('swurun%03d.nii', r), sprintf('wurun%03d.nii', r), sprintf('rp_run%03d.txt', r)}]; %#ok<AGROW>
end
for i = 1:numel(need)
    assert(exist(fullfile(datadir, need{i}), 'file') > 0, 'missing preproc output %s', need{i});
end
if ~cfg.keep_intermediate
    % raw copies (re-creatable from BIDS) and unwarped native-space images are not used downstream
    delete(fullfile(datadir, 'urun*.nii'));
    for r = 1:S.nRuns(idx)
        f = fullfile(datadir, sprintf('run%03d.nii', r));
        if exist(f, 'file'); delete(f); end
    end
end
fid = fopen(done, 'w');
fprintf(fid, 'preprocessed %s with ccnl_fmri_preproc on %s in %.1f min (%s, SPM %s)\n', ...
    sub, datestr(now), toc(t0)/60, version, spm('Ver'));
fclose(fid);
fprintf('%s preprocessing done in %.1f min\n', sub, toc(t0)/60);
end
