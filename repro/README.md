# Reproduction package: Tomov, Dorfman & Gershman (2018), *Neural computations underlying causal structure learning*, J Neurosci 38(32):7143-7157

This package regenerates every data figure and table of the paper from the raw BIDS dataset on OpenNeuro
(accession `ds00XXXX`, placeholder until release). It uses the **original** analysis code (`code/`,
Context-Learning-Data-Analysis@ccf670e) and the original pipeline: SPM12 **r6906** via ccnl-fmri
(`external/ccnl-fmri`, @e20482b), no fMRIPrep. The code changes are minimal, and every one is listed in
[PATCHES.md](PATCHES.md). What does and does not reproduce is listed under
[Known discrepancies](#known-discrepancies--deviations).

## Docker Hub image (this `repro-docker` branch)

The container is published on Docker Hub. It is the same image as `code/containers/con-repro.{tar,sif}` in the OpenNeuro dataset.

| | |
|---|---|
| image | [`docker.io/tomovm/con-repro`](https://hub.docker.com/r/tomovm/con-repro) |
| tags | [`6f5a47c`](https://hub.docker.com/r/tomovm/con-repro/tags?name=6f5a47c) (built from commit 6f5a47c), `latest` |
| digest | `sha256:5c7cb4229bdcee118141a507ab8a96020ad7157ac95d64ee7daa61d6a051376d` |
| pin | `docker.io/tomovm/con-repro@sha256:5c7cb4229bdcee118141a507ab8a96020ad7157ac95d64ee7daa61d6a051376d` |

The image contains the MathWorks MATLAB Runtime, which has its own licence (see [Licensing](#licensing)). It starts only if **you** accept that licence with `AGREE_TO_MATLAB_RUNTIME_LICENSE=yes`.
```bash
docker pull docker.io/tomovm/con-repro:6f5a47c                       # or pin: docker pull docker.io/tomovm/con-repro@sha256:5c7cb4229bdcee118141a507ab8a96020ad7157ac95d64ee7daa61d6a051376d
mkdir -p out
# figures from the cached (tier A) artifacts baked into the image (minutes; Table 2 needs tier B, below)
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/out docker.io/tomovm/con-repro:6f5a47c all_figures
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/out docker.io/tomovm/con-repro:6f5a47c check
# with the OpenNeuro dataset (raw BIDS at its root; tier B found at derivatives/con-repro automatically)
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v /path/to/ds00XXXX:/data/bids:ro -v $PWD/out:/out docker.io/tomovm/con-repro:6f5a47c bic
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v /path/to/ds00XXXX:/data/bids:ro -v $PWD/out:/out docker.io/tomovm/con-repro:6f5a47c all_figures
# Apptainer / Singularity
apptainer pull con-repro_6f5a47c.sif docker://docker.io/tomovm/con-repro:6f5a47c
apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind /path/to/ds00XXXX:/data/bids:ro,$PWD/out:/out con-repro_6f5a47c.sif all_figures
```
The stages are listed under [Tier B/C (from raw)](#tier-bc-from-raw). The primary, self-contained route is still the OpenNeuro dataset, described in the next section.

## How to reproduce

### Primary path: the OpenNeuro dataset (self-contained)
The OpenNeuro dataset contains everything you need:

| location in the dataset | what |
|---|---|
| `sub-*/`, `dataset_description.json`, ... | raw BIDS data (defaced T1w, BOLD, `events.tsv`) |
| `code/con-repro/` | this repository (snapshot of the release commit), with SPM12 r6906 in `deps/spm12`, the atlases and the tier-A artifacts |
| `code/containers/con-repro.{tar,sif}` + `con-repro.sha256` | the container (docker-archive and Apptainer image) |
| `derivatives/con-repro/` | tier B: first-level contrasts, ResMS, SPM.mat of the paper GLMs and the Searchmight maps (BIDS derivative) |

1. Download the dataset, e.g. `aws s3 sync --no-sign-request s3://openneuro.org/ds00XXXX ds00XXXX` (or `openneuro download`, or DataLad). For figures from the cached results only, you can skip `sub-*/`.
2. Point your coding agent at the skills in `code/con-repro/skills/`. For Claude Code, from the dataset root: `mkdir -p .claude && cp -r code/con-repro/skills .claude/skills`, or tell the agent to read `code/con-repro/skills/reproduce-figures/SKILL.md`. The skills detect what is available (container, MATLAB, BIDS, tier B), pick the cheapest path, run it and check every number against `expected/expected.tsv`.

The agent is optional; the same by hand:

**Container** (no MATLAB licence needed; see [Licensing](#licensing) for the Runtime licence flag):
```bash
cd ds00XXXX
docker load -i code/containers/con-repro.tar                    # image con-repro:r2024b; or use the .sif below
mkdir -p out
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD:/data/bids:ro -v $PWD/out:/out con-repro:r2024b all_figures
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD:/data/bids:ro -v $PWD/out:/out con-repro:r2024b check
# Apptainer / Singularity (HPC):
apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind $PWD:/data/bids:ro,$PWD/out:/out \
    code/containers/con-repro.sif all_figures
```
- The dataset root is mounted read-only as the BIDS input (`/data/bids`); all outputs go to `out/` (figures in `out/figures`).
- Tier A (group t-maps, RSA t-map, model fits) is inside the image; tier B is picked up from `/data/bids/derivatives/con-repro` automatically. Table 2 (BIC) needs tier B: `... con-repro:r2024b bic` before `all_figures`.
- From raw data: `preprocess 01`, `glm 163 01`, ... (see [Stages](#tier-bc-from-raw)).

**Your own MATLAB** (R2024b tested; Statistics and Machine Learning, Optimization, Signal Processing, Image Processing, Bioinformatics toolboxes):
```bash
cd ds00XXXX/code/con-repro
matlab -batch "addpath(pwd); repro('info'); repro('all_figures'); repro('check')"
```
Run from `<dataset>/code/con-repro`, the code needs **no environment variables**:
- `BIDS_DIR` defaults to the dataset root (two levels up), provided its `dataset_description.json` has `"DatasetType": "raw"` (or none).
- Tier B is found at `<dataset>/derivatives/con-repro` and gunzipped into the output directory as needed (never modified). Tier A comes from `artifacts/tmaps`.
- Outputs go **outside the dataset**, to `~/con-repro-out` (`DERIV_DIR`; figures in `~/con-repro-out/figures`), so the dataset can stay read-only.
- SPM12 r6906 is in `deps/spm12` in the dataset snapshot (in a git clone, run `./get_deps.sh` once).
- Override with `BIDS_DIR`, `DERIV_DIR`, `FIG_DIR`, `CON_TIERB_DIR`; `CON_USE_CACHE=0` disables tier A/B seeding. `repro('info')` prints the resolved paths.

### Alternatives
- **(a) GitHub:** `git clone -b repro https://github.com/tomov/Context-Learning-Data-Analysis && cd Context-Learning-Data-Analysis/repro`. This is branch `repro` of the original analysis repository, with this package in `repro/`. Run `./get_deps.sh` once (SPM12 r6906, sha256-pinned), then set `BIDS_DIR` to a downloaded copy of the dataset (tier B is then found at `$BIDS_DIR/derivatives/con-repro`). Without BIDS data, the behavioral figures and the tier-A imaging figures still run (`BEHAV_SOURCE` falls back to the original csv). Branch `repro-docker` adds the Docker Hub instructions.
- **(b) Docker Hub:** `docker.io/tomovm/con-repro` (same image as `code/containers/`); see branch `repro-docker`.
- **(c) Your own MATLAB, outside the dataset:** `addpath('<repo>'); repro(...)` with `BIDS_DIR`/`DERIV_DIR` set.

### What each tier gives
| tier | you need | gives you | time |
|---|---|---|---|
| **A. artifacts only** | container **or** MATLAB R2024b + toolboxes | Figs 3, 4, 5, 6, Tables 1, 3, 4, 5 and all in-text behavioral statistics, from the cached model fits and group/RSA t-maps | minutes (brain renders ~3 min each) |
| **B. from first-level contrasts** | + `derivatives/con-repro` | + Table 2 (BIC/BMS), group t-tests recomputed (`group 163`, `group 162`), Fig 6B/C recomputed (`classifier_behavior`) | about 1 h |
| **C. from raw BIDS** | + the BIDS data and a cluster | everything from preprocessing up | ~1.5 h per subject preprocessing, ~3 min per subject per GLM, RSA searchlight ~11 h on 11 cores |

Agents: the skills are in `skills/` (copy them to `.claude/skills` for Claude Code to discover them automatically).

### Tier A (minutes)
```matlab
% MATLAB, from the repo root
repro('all_figures'); repro('check')      % -> figures/*.png|pdf|json, figures/check_report.tsv
```
Without BIDS data the behavior comes from the original export shipped in `code/data` (`BEHAV_SOURCE=csv`).
With BIDS available, the default is `BEHAV_SOURCE=bids`: `fmri.csv` is regenerated from `*_events.tsv`
(verified identical to the original for every analysis-relevant column: `repro('check_behav')`).

### Tier B/C (from raw)
```bash
export BIDS_DIR=/path/to/ds_CON DERIV_DIR=/path/to/derivatives NCPU=4
./get_deps.sh                                   # SPM12 r6906 public tarball -> deps/spm12 (sha256-pinned)
matlab -batch "repro('preprocess','01')"        # per subject (~1.5 h); or the container: ... preprocess 01
matlab -batch "repro('glm',163,'01')"           # per subject per GLM
...
```
Full order (each stage skips finished work, so re-running after a failure resumes):
1. `preprocess <sub>` - 25 subjects (20 used); realign+unwarp, segment, coreg, normalise 2 mm, smooth 8 mm
2. `glm 163|165|162|161 <sub>`, `glm_nosmooth 143 <sub>` - 20 paper subjects
3. `group 163`, `group 162` (-> masks/mask.nii), `bic` (Table 2)
4. `betas feedback_onset`, `betas trial_onset` (GLM 143 per-trial betas, ~3.5 GB each), `rsa 1..22`, `rsa_show` (Fig 6A, Table 5)
5. `betas feedback_onset 1` (unsmoothed), `might prep`, `might <sub>` (LDA searchlight), `classifier_behavior` (after `rsa_show`; Fig 6B/C recomputed)
6. `all_figures`, `check`

Tier B starts at step 3 (`group`, `bic`) and step 5's `classifier_behavior`.

On Slurm: export `REPO`, `BIDS_DIR`, `DERIV_DIR`, then `pipeline/launch_preproc.sh` (resumable array, compiled
binary) and `pipeline/launch_downstream.sh` (dependency chain of arrays; logs in `$DERIV_DIR/logs`).
`pipeline/slurm/fasse_env.sh` holds the few cluster-specific settings (module names, partition `fasse`).
`repro('status')` prints per-subject progress.

## Configuration (environment variables, `repro_config.m`)
`BIDS_DIR`, `DERIV_DIR` (all outputs; the original code runs with cwd `DERIV_DIR/work`), `ARTIFACT_DIR`,
`SPM_DIR` (default `deps/spm12`), `FIG_DIR` (default `figures/`, or `DERIV_DIR/figures` inside the dataset / compiled),
`CON_TIERB_DIR` (tier B; default `<dataset>/derivatives/con-repro`), `CON_USE_CACHE=0` (no tier A/B seeding),
`NCPU`, `BEHAV_SOURCE` (default `bids` if `BIDS_DIR/sub-01` exists, else `csv` |
`bids+csv` = BIDS where available, original csv for the rest), `KEEP_INTERMEDIATE=1` (keep `run*/urun*` NIfTIs),
`TAB_MODELS=recompute` (rebuild Table 1 from fits instead of the published cache), `FIG6_SOURCE=recomputed`.

## Figures and tables

| Paper | Command | Source (default) | Checked numbers (`expected/expected.tsv`) |
|---|---|---|---|
| Fig 1, 2 | - | schematics, not data | - |
| Fig 3A/B + learning stats | `figure fig3` | behavior + cached M1M2M3 fit | accuracy, SEM, t, df, p |
| Fig 4A/B + generalization stats | `figure fig4` | behavior + cached fit | t38 x3, model-vs-fMRI r |
| Table 1 | `figure tab1` | published cache (`TAB_MODELS=recompute` to rebuild) | all params, PXP, r, p |
| Fig 5A/B | `figure fig5` | group t-maps GLM 163 / 162 | rendered surface maps |
| Table 2 | `figure tab2` | `ccnl_bic` on GLMs 163/165/162/161 | PXP |
| Tables 3, 4 | `figure tab3`, `figure tab4` | GLM 163 / 162 group maps | min cluster extent 211 / 195 |
| Fig 6A | `figure fig6` | RSA searchlight t-map | rendered map |
| Fig 6B/C | `figure fig6` | `correlate_classifier_with_behavior_3.mat` (published; `FIG6_SOURCE=recomputed`) | r, p for ROIs 3, 5 |
| Table 5 | `figure tab5` | RSA t-map + classifier file | adjusted p, min extent 253 |

Brain maps are rendered headlessly (`pipeline/figures/render_brain_map.m`: bspmview's fsaverage6 surface
renderer, p < .001 voxelwise, cluster-FWE .05 extent from `bspm_cluster_correct`), to resemble the original
bspmview screenshots (`expected/original_panels/`), not to match them pixel for pixel.

## Paper <-> code naming
Paper GLM 1/2/3/4 = code GLM 163/165/162/161. Paper M3 ("irrelevant cue") = code M1' (`which_structures=[1 1 0 1 0]`);
code condition "additive" = paper "irrelevant cue". EXPT subject index = position in the 25-subject list
(con001-015, 017, 018, 021-028); BIDS `sub-XX` = original subject number; paper subjects = `con_subjects().good_bids`.

## Known discrepancies / deviations
- **ccnl-fmri version**: SPEC names 8df1079 (2016); we vendor **e20482b** (2018-02-23), the version used for GLMs
  161-165 and the RSA. Preprocessing is step-for-step identical between them; e20482b averages (not sums) contrast
  weights (t-maps identical) and uses `mthresh=0.4`.
- **SPM12 r6906 bug**: the public r6906 `spm_est_non_sphericity.m` crashes first-level estimation; the r6913 version
  (as in the lab install) is overlaid from `external/spm12_patches/`.
- **load_data.m** format string had 35 fields for a 34-column csv (fixed).
- **Classifier smoothing**: `might.m` at HEAD had `use_nosmooth=false`; the paper and the downstream file names use
  unsmoothed data, so it is set to true. The RSA uses smoothed data (as in the code and the paper).
- **Table 5 "adjusted" p** is Šidák `1-(1-p)^6` in the code; the paper says Bonferroni. We reproduce the code.
- **Generalization t-tests** are unpaired `ttest2` (df 38) in the code; the paper says paired. We reproduce the code.
- **Table 1 M1/M2/M3 rows**: their fit file (`..._M1M2M1_separate_...`) is not in the original repository; the cached
  table is used by default, and `repro('fit','separate')` refits them (results/refit/) for `TAB_MODELS=recompute`.
  Fit commands for flat_collins / q_learning_2 / separate are inferred from the cached result files.
- **GLM 161** has no `trial_onset` regressor (paper says all GLMs had one) - reproduced as coded.
- **Dummy scans**: the paper says 5 TRs were discarded; the converted runs have 100 volumes and onsets are relative to
  the first saved volume, as in the original GLMs. Nothing is discarded here either.
- **BIDS behavior**: one test-trial timeout (con001 run 6, test trial 4) has `response.corr=1` in the original csv but
  `n/a` in BIDS; `response.corr` is only ever used on training trials. Columns unused by the analyses (ITI wall times,
  etc.) are not in BIDS and are written as NaN.
- Searchmight's bundled `repmat.mexa64` (shadows the builtin) was removed.
- **rsatoolbox `squareRDMs`** (called by `compute_rdms.m`) is not in the analysis repository; a minimal stand-in is
  in `external/helpers/squareRDMs.m` (see PATCHES.md).
- **Table 2 (GLM PXPs) does not reproduce - a genuine data difference, not a code-path one.**
  From-raw GLMs 163/165/162/161 give PXP 0.226 / 0.239 / 0.317 / 0.219 vs the paper's 0.401 / 0.099 / 0.401 / 0.099.
  Evidence (`pipeline/diagnostics/diag_tab2.m`):
  - The per-subject evidence is completely decisive: BIC = N*sum(log ResMS) + K log N over ~215,000 voxels, and the
    smallest log-evidence gap between a subject's best and second-best GLM is 15,867. PXP then depends only on how
    many subjects each GLM wins. Ours: 4 / 5 / 8 / 3 (163/165/162/161), which reproduces our PXPs exactly.
  - Feeding mfit's `bms` decisive evidence with a winner split of **8 / 2 / 8 / 2** reproduces the paper's numbers to all
    four decimals (0.4009 / 0.0993 / 0.4006 / 0.0992); no other split comes within 0.026. So the published table came from
    this same code path (same `bms`, 4 GLMs, 20 subjects), with 8 subjects favouring GLM 1, 2 GLM 2, 8 GLM 3, 2 GLM 4.
  - The difference is which GLM wins in individual subjects. GLMs 163 and 165 differ only in summed vs MAP KL weights
    (nearly collinear regressors), so tiny changes in the residuals flip the winner; with the re-preprocessed data
    (dcm2niix BIDS conversion, SPM12 r6906 vs the 2016 pipeline) 4 of the paper's GLM-1 subjects move to GLM 2/4.
  - Direct test (`diag_tab2_legacy.m`, `diag_tab2_legacy_summary.m`): the original first-level outputs do not survive,
    but the authors' 2016 preprocessed images do for paper subjects 1, 2, 4, 6, 10, 11, 12 (subject 13's are
    incomplete). Running the same GLMs + BIC on those images instead of ours gives the same winner in 6 of 7 subjects;
    subject 10 flips from GLM 2 (165, ours) to GLM 1 (163, original preprocessing) - in the direction of the paper's
    8 GLM-1 winners. The BIC code is the same; the input images decide the split.
  - `repro check` reports these 4 rows as KNOWN.
  - **Defacing does not explain the Table 2 / extent differences.** The published T1w images are pydeface'd. To test
    whether this matters, the T1w of the paper's 20 subjects was re-converted from the original DICOMs with the same
    dcm2niix (v1.0.20200331) and flags but without pydeface (kept privately, deleted after the test). Everything else
    (BOLD files, compiled binary, group mask) was identical. Preprocessing, GLMs 163/165/162/161 and BIC were then
    rerun (`pipeline/diagnostics/deface_test/`).
    - Defacing does move the preprocessing: the MNI -> native-EPI mapping shifts by 0.42 mm on average (per-subject
      mean 0.09-0.75 mm, max 2.85 mm), and the normalised mean EPI correlates r = 0.94-0.999 between the two runs.
    - But **all 20 per-subject BIC winners are identical** with and without defacing. The winner split
      (GLM 1/2/3/4 = 163/165/162/161) is 4/5/8/3 in both, and the PXPs are identical to 4 decimals
      (0.2261 / 0.2386 / 0.3168 / 0.2185) vs the paper's 0.4009 / 0.0993 / 0.4006 / 0.0992 (implied split 8/2/8/2).
      Defacing changes the log-evidence differences by a median of about 3,700, while the gaps between GLMs are a median of about 309,000.
    - The paper's proposed model (GLM 1, code 163) and the clustering comparison model (GLM 3, code 162; Collins-style
      RL + clustering) together win 12/20 subjects here (4 + 8), with or without defacing, vs 16/20 (8 + 8) in the paper; the
      difference is 4 subjects for which GLM 1 loses to GLM 2 (165) or GLM 4 (161).
    - Minimum cluster extents without defacing: Table 3 250 (defaced 250, paper 211), Table 4 176 (defaced 182, paper 195).
    - A control run (sub-10, defaced T1, same binary) reproduced the main run bit-for-bit, so every difference above
      is due to the T1 alone.
    - Conclusion: the per-subject GLM flips come from the BOLD inputs / preprocessing software, not from defacing.
      On the 7 subjects whose 2016 preprocessed images survive, our winners agree with the original images in 6/7
      either way (subject 10: 165 here, 163 on the 2016 images). What remains is the DICOM -> NIfTI conversion of the
      BOLD data (dcm2niix vs the 2016 lab conversion) and SPM12 r6906 vs the 2016 lab SPM12 build, which this test
      cannot separate.
- **Tables 3-5 "minimum cluster extent" (211 / 195 / 253 in the paper; ours 250 / 182 / 177) - same rule, different maps.**
  Evidence (`pipeline/diagnostics/diag_extent.m`):
  - The number in the table legends is the third output of `bspm_cluster_correct` -> SPM's `spm_uc_clusterFDR`:
    the size of the **smallest observed cluster** whose random-field cluster-level FWE p is <= .05 (voxelwise p < .001,
    df = 19). It is not a fixed critical size, so it changes whenever any small cluster appears, grows or disappears.
  - The rule itself is satisfied by the paper's numbers: with our group smoothness (FWHM about 6 x 6 x 5.6 voxels,
    about 1000 resels) the RFT critical cluster size is 158-172 voxels for every contrast, below all of 211 / 195 / 253
    and all of ours. Nothing indicates a different threshold, extent rule or software in the paper.
  - The peaks and regions of Tables 3/4 agree closely (e.g. Table 3 R MFG BA9 (46,14,50) vs paper (44,12,50);
    Table 4 precuneus (2,-62,42) vs (6,-68,48)); the t values and the small clusters at the threshold differ
    (Table 3 peak t 10.7 vs 8.4).
  - Table 5's extent is computed with the group SPM.mat that sits next to the RSA t-map. The original code does not say
    which one it was; `rsa_show` copies GLM 163 con1's (smoothness as above), which is our best guess.
  - `repro check` reports these 3 rows (and the 4 Table 2 rows) as KNOWN: outside tolerance, documented here.
- **Fig 6A / Table 5 (searchlight RSA) only partly reproduces**: from-raw RSA gives 5 clusters (p<.001, FWE .05,
  min extent 177 vs paper 253): R angular (34,-58,44) t=7.06, a large R fusiform/occipital cluster (6714 voxels),
  L and R precentral, and L IFG pars triangularis (-58,14,28). The paper's L inferior parietal and R anterior
  insula clusters (the Fig 6B/C ROIs) are not separate clusters, so the recomputed classifier-behaviour
  correlations (`tab5.json` "recomputed") do not show the paper's effects (best r = 0.38, p = 0.10). Fig 6B/C and
  Table 5 r/p use the published cache by default (`FIG6_SOURCE=recomputed` switches B/C).
- **Brain renders** use bspmview's `surfPlot6` headless with a trilinear (8-voxel) volume-to-surface mapping. Small
  uncoloured specks remain inside clusters where fsaverage6 vertices fall outside the suprathreshold voxels; the
  original panels were made interactively with bspmview and look similar but not identical.

## Validation done so far (FASSE, Dec 2026)
- `check_behav`: BIDS events -> fmri.csv identical to the original export for all analysis columns (onsets within
  5e-5 s rounding); GLM 163/165/162/161/143 multi-condition structures identical for sub-01, GLM 163 for all
  BIDS subjects.
- Behavioral figures (BEHAV_SOURCE=csv): every Fig 3 / Fig 4 / Table 1 / Fig 6B/C / Table 5 r,p number PASSes.
- Refits on the pilot data reproduce the published parameters exactly for M1M2M3, simple RL and RL+generalization;
  RL+clustering (CRP, stochastic) lands close (e.g. alpha 0.860 vs 0.840).
- Preprocessing of sub-01 (SPM12 r6906 + overlay, R2024b) vs the legacy 2016 con001 preprocessing: motion parameters
  agree to < 0.01 mm / 2e-4 rad; smoothed normalized time series correlate at median r = 0.99 per voxel (relative RMS
  difference 3%). The BIDS NIfTIs (dcm2niix) store the same data with a different voxel order/header than the legacy
  FreeSurfer conversion, which shifts the starting point of segmentation/normalisation slightly.
- Table 1 fully recomputed (`TAB_MODELS=recompute`, with the refit single-structure M1/M2/M3 models): all parameters,
  r and p match the paper; PXPs agree to +-0.0002 (`bms` is sampling-based).
- First-level GLMs 163/165/162/161 and 143 (smoothed and unsmoothed) run for all 20 subjects (2-3 min each);
  compiled and interactive preprocessing give bit-identical output.
- All 25 subjects preprocessed from the OpenNeuro BIDS data. `check_behav` on all 25: IDENTICAL.
- Group GLMs 163/162: the significant regions of Fig 5 / Tables 3-4 are reproduced (see Known discrepancies for
  the extents). Table 2 does not reproduce.

## Licensing
- **Data.** The OpenNeuro dataset's CC0 licence covers the **data only**: raw BIDS and the tier-B derivatives. It does **not** cover the code or the third-party software shipped with the code or inside the container.
- **MATLAB Runtime.** The container image contains the MathWorks **MATLAB Runtime** (base image `containers.mathworks.com/matlab-runtime:r2024b`), which is governed by the MathWorks MATLAB Runtime licence.
  - The image will not start until you accept that licence by setting `AGREE_TO_MATLAB_RUNTIME_LICENSE=yes` (`-e` with Docker, `--env` with Apptainer).
  - The flag is deliberately not set in the image: accepting the licence is your decision; read it first.
- **SPM12** (r6906, in `deps/spm12`, in the compiled binary and fetched by `get_deps.sh`) is licensed under the **GNU GPL v2**. Source: https://www.fil.ion.ucl.ac.uk/spm/ and https://github.com/spm/spm12.
- **bspmview** (`external/bspmview`, brain renders) is GPL-3; **ccnl-fmri** and **mfit** are MIT; Searchmight and the helpers are as noted in `external/PROVENANCE.md`.
- **Original analysis code** (`code/`) (c) the authors.

## Layout
`code/` original code (PROVENANCE.md) · `pipeline/` BIDS adapters, stage wrappers, Slurm scripts, figure scripts ·
`external/` vendored deps (PROVENANCE.md) · `artifacts/` cached fits (MANIFEST.tsv) · `expected/` paper numbers and
original panels · `docker/` container · `skills/` agent skills (move to `.claude/skills/`).
