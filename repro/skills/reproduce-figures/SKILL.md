---
name: reproduce-figures
description: Reproduce the figures and tables of Tomov, Dorfman & Gershman (2018, J Neurosci; "CON" causal structure learning fMRI) from the OpenNeuro dataset or this repo - detects what is available (container, MATLAB, BIDS data, tier-B derivatives), picks the cheapest path, runs it and verifies the numbers against the paper.
---
# Reproduce the CON paper

1. **Inventory.** Usual layout = the OpenNeuro dataset: `<dataset>/code/con-repro` (this repo, SPM12 in
   `deps/spm12`), `<dataset>/code/containers/con-repro.{tar,sif}` (+ `.sha256`), `<dataset>/derivatives/con-repro`
   (tier B), raw BIDS at `<dataset>/sub-*`. In a git clone instead: run `./get_deps.sh` for SPM12, and set `BIDS_DIR`.
   - Container? `docker image ls con-repro`, the `.sif`, or `docker load -i code/containers/con-repro.tar`
     (verify with `sha256sum -c code/containers/con-repro.sha256` from `code/containers`).
   - MATLAB? `matlab -batch "ver"` needs R2024b (or close) with Statistics, Optimization, Signal, Image Processing, Bioinformatics.
   - BIDS? `<dataset>/sub-01/func/sub-01_task-*_bold.nii.gz`. Tier B? `<dataset>/derivatives/con-repro/glmOutput`.
   - Earlier outputs? `~/con-repro-out` (default `DERIV_DIR` inside the dataset), `$DERIV_DIR/glmOutput/model163`.
   On a shared cluster run MATLAB/containers only inside batch jobs, never on a login node.
2. **Pick a tier**:
   - Figures from cached results (Figs 3-6, Tables 1, 3-5) -> skill `run-from-artifacts` (minutes; tier A is
     inside the repo and the image).
   - Table 2 (BIC) and recomputed group maps / Fig 6B/C -> tier B: `repro('group',163)`, `repro('group',162)`,
     `repro('bic')`, `repro('classifier_behavior')` (about 1 h; tier B is found automatically).
   - Everything from raw data -> skill `run-from-raw` (about 1-2 days of cluster time).
3. **Run** then **verify**: `repro('check')` (or container `check`) writes `check_report.tsv` in the figure
   directory (`~/con-repro-out/figures` inside the dataset, `$DERIV_DIR/figures` in the container,
   `<repo>/figures` in a plain clone) with PASS/FAIL/MISSING per paper number (expected/expected.tsv).
   MISSING means the stage producing it has not run yet.
4. **Report** a table: figure -> status (PASS / FAIL with observed vs expected / not run). Known FAILs (Table 2 PXP,
   Tables 3-5 minimum cluster extents) and the RSA/classifier differences are explained in README
   "Known discrepancies"; anything else is new. Look at the PNGs next to `expected/original_panels/`.

Command forms: MATLAB (from `<dataset>/code/con-repro`, no env vars needed) `addpath(pwd); repro('figure','fig3')`;
compiled `mccout/run_repro.sh <MATLAB or runtime root> figure fig3`;
container `docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v <dataset>:/data/bids:ro -v <out>:/out con-repro:r2024b figure fig3`
(the user must agree to the MATLAB Runtime licence - ask them before setting the flag).
Figure names: fig3 fig4 tab1 fig5 tab2 tab3 tab4 fig6 tab5 (`all_figures` runs all; failures are listed in
`make_figure_status.tsv` and do not stop the others). Brain renders take about 3 min each on a CPU node.
