# Patches to vendored code

Original analysis code: `Context-Learning-Data-Analysis` @ ccf670e, vendored verbatim into `code/`
(commit fc1e625). Every later edit is marked `[repro patch]` in the source; `git diff fc1e625 -- code external`
shows them exactly. None changes a numerical computation of the published analyses.

| File | Patch | Why |
|---|---|---|
| code/load_data.m | fMRI `textscan` format reduced to the 34 columns that `fmri.csv` actually has; `data.trialEndWallTime` dropped | off-by-one: format had 35 specifiers, which misaligned/failed under R2024b |
| code/context_expt.m | paths from `repro_config()` (`preproc_dir/sub-XX`, `glm_dir`, deriv-dir `rsadir`) | hard-coded CBS/Odyssey paths |
| code/context_getSubjectsDirsAndRuns.m | subject dirs = `sub-XX` (BIDS label = original subject number); originals kept in comment | preprocessed data now staged from BIDS |
| code/show_figure.m | returns a `report` struct (learning/generalization stats, Table 1 models/pxp, Table 2 glm/pxp); 3 `print` calls of learning curves commented out; `tab:models` cache can be bypassed with `TAB_MODELS=recompute` | machine-readable output for `repro check`; no hard-coded output paths |
| code/rdms_searchlight.m | output dir `rdms/M1M2M1_4mm`, created if missing | relative path existed only on the original cluster |
| code/rdms_searchlight_show.m | `_ordered` dirname override commented out (it pointed at a different, non-paper run); `bspmview` only if interactive | headless |
| code/might.m | script -> `function might(subjs)`; Mac `addpath` removed; `use_nosmooth = true` (paper: classifier on unsmoothed data); meta.mat created via `createMetaFromMask` if missing; neighbours cached; per-subject skip + `rng(subj)`; group maps only when all subjects ran; bspmview commented | Slurm-array friendly, deterministic; HEAD had `use_nosmooth=false` contrary to the paper Methods |
| external/searchmight | `repmat.c`/`repmat.mexa64` removed | shadows MATLAB builtin `repmat` and breaks SPM/stats code |
| external/bspmview/surfPlot6.m | `'Renderer','zbuffer'` removed | zbuffer no longer exists in R2014b+ |
| external/spm12_patches/spm_est_non_sphericity.m | r6913 version (from lab SPM12) overlaid on public SPM12 r6906 | r6906 file is broken (`M` undefined, missing `isfield(SPM,'xVol')`) and crashes 1st-level estimation |

Not patches but additions: `pipeline/ccnl_fmri_glm_nosmooth.m` (copy of ccnl `ccnl_fmri_glm` @ e20482b with
`_nosmooth` modeldir and `wu` scans, as the lab did for GLM 143), `external/bspmview/colormap_signed.m`
(extracted from bspmview.m), `external/helpers/mni2cor.m`.

## external/helpers/squareRDMs.m (added)
`compute_rdms.m` calls rsatoolbox's `squareRDMs`, which the original code took from the lab's
`ConLearn/libs/rsatoolbox/Engines` copy (see `code/startup.ncf.m`); it is not in the analysis repository and not on
FASSE. A minimal stand-in reproduces the only behaviour used (pdist vector -> square RDM with zero diagonal, i.e.
`squareform`). Found when the first full searchlight run failed with "Unrecognized function or variable 'squareRDMs'".

## pipeline/build_compiled.m: SPM bundled without external/ (2026-12-15)
`-a deps/spm12` put FieldTrip's `external/{stats,signal,images}` stand-ins (binopdf, tcdf, tinv, nanmean,
filtfilt, ...) on the deployed path ahead of the MATLAB toolboxes; FieldTrip's `binopdf` rejects a vector p and
broke `correlate_classifier_with_behavior_3`. SPM's `external/` (FieldTrip/MEG readers) is MEEG-only, so it is no
longer bundled. Interactive runs never had it on the path. Outputs built with the earlier binary: preprocessing
was bit-identical to interactive MATLAB; the searchlight t values do not go through tcdf (only its p values,
which no figure uses).
