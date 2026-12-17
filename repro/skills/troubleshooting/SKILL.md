---
name: troubleshooting
description: Known pitfalls when running the CON (Tomov 2018) reproduction - SPM/MATLAB version issues, paths, subject indexing, missing inputs, compiled binary and container problems.
---
# Troubleshooting

- `Undefined function or variable 'M'` in `spm_est_non_sphericity` -> the r6913 overlay is not ahead of SPM on the
  path; always start through `setup_paths`/`repro` (check `repro('info')` "which" lines).
- `repmat` errors inside SPM/stats -> some Searchmight `repmat.mexa64` is on the path; remove it.
- `File "masks/mask.nii" does not exist` -> run `group 163` first (it creates `work/masks/mask.nii`).
- `contrasts.mat` missing in `glmOutput/model163` -> group stage not run.
- Subject indices: EXPT index = position in the 25-subject list, not the BIDS number (sub-17 = index 16,
  sub-28 = index 25). Use labels ('17') with `repro`; it converts.
- `BIDS events for sub-XX incomplete` with BEHAV_SOURCE=bids -> all 25 subjects' events are needed to rebuild
  fmri.csv; use `BEHAV_SOURCE=bids+csv` (fills from the original export) or `csv`.
- Concurrent jobs share `$DERIV_DIR/work`; don't mix BEHAV_SOURCE values between simultaneous jobs.
- Compiled binary: first argument of `run_repro.sh` is the MATLAB (or Runtime) root, e.g. `/usr/local/MATLAB/R2024b`;
  set `MCR_CACHE_ROOT` to a local writable dir on clusters (fasse_env.sh does).
- Headless rendering: figures use `figure('Visible','off')`; if OpenGL fails run MATLAB with `-softwareopengl`.
- `~/matlab/startup.m` adding dead paths prints warnings only; it is never compiled in (`mcc -N`).
- Preprocessing re-run: delete `preproc/sub-XX/PREPROC_DONE` (inputs are re-staged from BIDS).
- `ln: failed to create symbolic link .../work/atlases: File exists` (older binaries) -> a dangling `work/atlases`
  link from an earlier compiled run; delete it (current code copies the atlases when compiled).
- `Unrecognized function or variable 'squareRDMs'` -> old checkout; `external/helpers/squareRDMs.m` provides it.
- `binopdf: probability should be a scalar` in `classifier_behavior` (compiled) -> binary built with SPM's
  FieldTrip stand-ins on the path; rebuild with the current `build_compiled.m` (SPM `external/` excluded).
- RSA tasks failing on a corrupt `betas_trial_onset_mask.mat` -> it was being created by many tasks at once; delete it,
  run `betas trial_onset` once, then the `rsa` array.
- `classifier_behavior`: `searchlight_tmap_posterior_feedback_onset.nii does not exist` -> run `rsa_show` first
  (the classifier ROIs are the RSA clusters).
- Tier B not used -> `repro('info')` shows `tierb_dir`; set `CON_TIERB_DIR=<dataset>/derivatives/con-repro`.
  Seeded subject directories get a `GLM_DONE` marker and no betas; `group` then uses `ccnl_fmri_con_grouponly`.
- Outputs appear in `~/con-repro-out` when running from `<dataset>/code/con-repro` - that is the intended default
  (the dataset stays read-only); set `DERIV_DIR` to change it.
