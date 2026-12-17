---
name: run-from-artifacts
description: Regenerate the CON paper's figures and tables (Figs 3-6, Tables 1, 3-5, in-text statistics) from the cached artifacts shipped in this repo (model fits, group and RSA t-maps), without any fMRI processing; Table 2 additionally from the tier-B first-level outputs. Takes minutes.
---
# From cached artifacts (no fMRI processing)

Inputs: `code/data/{fmri,pilot}.csv` (original behavioral exports) or BIDS `*_events.tsv`;
tier A `artifacts/results/*.mat` (published model fits, Table 1 cache, classifier-behavior correlations) and
`artifacts/tmaps/` (group t-maps + SPM.mat of GLMs 163/162, RSA t-map, group mask; see `artifacts/MANIFEST.tsv`
and `artifacts/tmaps/MANIFEST.tsv`); optionally tier B `<dataset>/derivatives/con-repro`. Tier A/B files are
copied (gunzipped) into `DERIV_DIR` on first use and never overwrite locally computed files.

Own MATLAB, inside the OpenNeuro dataset (no env vars; outputs in `~/con-repro-out`):
```bash
cd <dataset>/code/con-repro
matlab -batch "addpath(pwd); repro('all_figures'); repro('check')"
# Table 2 needs tier B:  matlab -batch "addpath(pwd); repro('bic'); repro('figure','tab2'); repro('check')"
```
In a plain clone: `./get_deps.sh` once (SPM12), then the same with `DERIV_DIR` set; without BIDS the behavior comes
from the original csv automatically.
Container (no MATLAB licence; the user must agree to the MATLAB Runtime licence first):
```bash
mkdir -p out; docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v <dataset>:/data/bids:ro -v $PWD/out:/out con-repro:r2024b all_figures
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v <dataset>:/data/bids:ro -v $PWD/out:/out con-repro:r2024b check   # -> out/figures/check_report.tsv
```
Expected: all fig3/fig4/tab1/fig6/tab5.published rows PASS; Table 2 PXP and the Tables 3-5 minimum cluster
extents FAIL by design (README "Known discrepancies"); without tier B, tab2 rows are MISSING.

Optional deeper checks:
- `TAB_MODELS=recompute` -> Table 1 recomputed from the fit files (BMS on fMRI log-likelihoods) instead of the cache;
  the single-structure rows need `repro('fit','separate')` first (fit file not in the original repo).
- `repro('fit','M1M2M1')` etc. refit a model on the pilot data (25 fmincon starts; 10 min - few h each) ->
  `$DERIV_DIR/work/results/refit/refit_vs_published_<name>.json`. Report how close the refit is to the published
  parameters; downstream figures always use the published fit.
