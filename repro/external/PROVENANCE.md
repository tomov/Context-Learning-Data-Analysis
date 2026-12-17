# Provenance of external code

| Dir | Source | Version | License |
|---|---|---|---|
| ccnl-fmri | github.com/sjgershm/ccnl-fmri | **e20482b (2018-02-23)**, the version in use when GLMs 161-165 / RSA were run. SPEC.md names 8df1079; preprocessing steps are identical between the two, but e20482b is what produced the published GLMs (`mthresh=0.4`, contrast averaging `convec/N`, `cd(modeldir)` before create_multi). t-maps are invariant to the contrast scaling. | MIT |
| mfit | /n/gershman_ncf_l3/Lab/scripts/mfit (lab copy) | as of 2026 | MIT |
| searchmight | Searchmight toolbox (F. Pereira), lab copy | - repmat mex (see PATCHES.md) | see its README |
| bspmview | bspmview (B. Spunt): `surfPlot6.m`, `fsaverage6.mat`, `colormap_signed` | lab copy; zbuffer patch | GPL-3 |
| helpers | `linspecer.m` (J. Lansey, BSD), `wse.m` (within-subject error, lab), `cor2mni.m`/`mni2cor.m` (lab) | lab copies | as noted |
| spm12_patches | `spm_est_non_sphericity.m` from SPM12 r6913 (lab install) | overlays deps/spm12 (r6906, get_deps.sh, sha256 780461fd...) | GPL-2 |
