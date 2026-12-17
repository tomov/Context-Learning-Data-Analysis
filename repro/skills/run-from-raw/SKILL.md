---
name: run-from-raw
description: Run the full CON (Tomov 2018 J Neurosci) pipeline from the raw OpenNeuro BIDS dataset - SPM12 r6906 preprocessing, first-level GLMs, group stats, BIC, searchlight RSA, Searchmight decoding - to every figure, locally or on Slurm, with resume-after-failure.
---
# From raw BIDS

## 0. Data and code
- Download: `openneuro-py download --dataset ds00XXXX --target-dir bids` (or `datalad install
  https://github.com/OpenNeuroDatasets/ds00XXXX.git && datalad get .`, or
  `aws s3 sync --no-sign-request s3://openneuro.org/ds00XXXX bids/`). Needs ~25 subjects x 9 runs (sub-03: 5, sub-09: 6).
- Own MATLAB: `./get_deps.sh` (SPM12 r6906). Container: no setup.
- `export BIDS_DIR=$PWD/bids DERIV_DIR=$PWD/derivatives NCPU=4`; check with `repro('status')`.

## 1. Stages, resources (per job), outputs
| Stage | Command | Jobs | CPU / RAM / time each |
|---|---|---|---|
| preprocessing | `preprocess <sub>` | 25 (20 needed: 01 02 04 06 10-15 17 18 21-28) | 4 / 24 GB / ~1.5 h |
| first-level GLMs | `glm 163 <sub>`, also 165, 162, 161; `glm_nosmooth 143 <sub>` | 5 x 20 | 2 / 16 GB / 0.5-1.5 h |
| group + Table 2 | `group 163`, `group 162`, then `bic` | 3 | 2 / 16-24 GB / <1-3 h |
| RSA betas | `betas feedback_onset`, `betas trial_onset` (both, before `rsa`) | 2 | 2 / 48 GB / ~1 h (writes ~3.5 GB each) |
| RSA searchlight | `rsa <1..22>` then `rsa_show` | 22 + 1 | 2 / 50 GB / up to 24 h |
| decoding | `betas feedback_onset 1` (unsmoothed), `might prep` (48 GB), `might <sub>` (20), `classifier_behavior` (after `rsa_show`: it uses the RSA clusters as ROIs) | 23 | 2 / 24 GB / <=24 h |
| figures | `all_figures`, `check` | 1 | minutes |

Order: preprocess -> glm -> group(163) -> {bic, betas -> rsa -> rsa_show, might} -> classifier_behavior (needs rsa_show) -> figures.
`group 163` creates `work/masks/mask.nii`, which betas/RSA/BIC/might need.

## 2. Running
- Local loop: `for s in 01 02 04 ...; do matlab -batch "repro('preprocess','$s')"; done` (or `docker run ... preprocess $s`).
- Slurm (FASSE example): `export REPO=<repo> BIDS_DIR=<dataset> DERIV_DIR=<out>`; `pipeline/slurm/fasse_env.sh` holds module names/partition:
  `pipeline/launch_preproc.sh` (array over subjects with complete BIDS, skips finished/queued ones; re-run it when
  more data arrive) then `pipeline/launch_downstream.sh [--from glm|group|betas|rsa|might|figures]`.
  Both use the compiled binary `mccout/repro` (build: `sbatch pipeline/slurm/build_compiled.sbatch`); `USE_MATLAB=1`
  uses licensed MATLAB instead. Cluster etiquette: poll the queue rarely, read logs in `$DERIV_DIR/logs/`.
- Resume: every stage skips finished outputs (`PREPROC_DONE`, `ResMS.nii`, existing searchlight/might files), so
  re-running the same command after a failure continues where it stopped.

## 3. Verify
`repro('check')` -> `check_report.tsv`. Imaging numbers checked: Table 2 PXP, Tables 3/4/5 minimum cluster extents;
Fig 6B/C r/p with `FIG6_SOURCE=recomputed` should be close (not identical: classifier folds are randomized,
seeded per subject here). Compare rendered maps with `expected/original_panels/`. `repro('check_behav')` verifies the
BIDS events reproduce the original behavioral file and GLM regressors.
