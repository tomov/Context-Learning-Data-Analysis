# Deface isolation test (Table 2 and Tables 3/4): results

**Text as integrated into README "Known discrepancies":**

> - **Defacing does not explain the Table 2 / extent differences.** The published T1w images are pydeface'd. To test
>   whether this matters, the T1w of the paper's 20 subjects was re-converted from the original DICOMs with the same
>   dcm2niix (v1.0.20200331) and flags but without pydeface (kept privately, deleted after the test). Everything else
>   (BOLD files, compiled binary, group mask) was identical. Preprocessing, GLMs 163/165/162/161 and BIC were then
>   rerun (`pipeline/diagnostics/deface_test/`).
>   - Defacing does move the preprocessing: the MNI -> native-EPI mapping shifts by 0.42 mm on average (per-subject
>     mean 0.09-0.75 mm, max 2.85 mm), and the normalised mean EPI correlates r = 0.94-0.999 between the two runs.
>   - But **all 20 per-subject BIC winners are identical** with and without defacing. The winner split
>     (GLM 1/2/3/4 = 163/165/162/161) is 4/5/8/3 in both, and the PXPs are identical to 4 decimals
>     (0.2261 / 0.2386 / 0.3168 / 0.2185) vs the paper's 0.4009 / 0.0993 / 0.4006 / 0.0992 (implied split 8/2/8/2).
>     Defacing changes the log-evidence differences by a median of about 3,700, while the gaps between GLMs are a median of about 309,000.
>   - The paper's proposed model (GLM 1, code 163) and the clustering comparison model (GLM 3, code 162; Collins-style
>     RL + clustering) together win 12/20 subjects here (4 + 8), with or without defacing, vs 16/20 (8 + 8) in the paper; the
>     difference is 4 subjects for which GLM 1 loses to GLM 2 (165) or GLM 4 (161).
>   - Minimum cluster extents without defacing: Table 3 250 (defaced 250, paper 211), Table 4 176 (defaced 182, paper 195).
>   - A control run (sub-10, defaced T1, same binary) reproduced the main run bit-for-bit, so every difference above
>     is due to the T1 alone.
>   - Conclusion: the per-subject GLM flips come from the BOLD inputs / preprocessing software, not from defacing.
>     On the 7 subjects whose 2016 preprocessed images survive, our winners agree with the original images in 6/7
>     either way (subject 10: 165 here, 163 on the 2016 images). What remains is the DICOM -> NIfTI conversion of the
>     BOLD data (dcm2niix vs the 2016 lab conversion) and SPM12 r6906 vs the 2016 lab SPM12 build, which this test
>     cannot separate.

## Details

| | defaced (published) | undefaced | 2016 legacy images (7 subj.) | paper |
|---|---|---|---|---|
| winners 163/165/162/161 | 4 / 5 / 8 / 3 | 4 / 5 / 8 / 3 | subj 1,2,10,12: 163; 4,6: 162; 11: 161 | 8 / 2 / 8 / 2 |
| PXP | .2261 .2386 .3168 .2185 | .2261 .2386 .3168 .2185 | - | .4009 .0993 .4006 .0992 |
| same winner as defaced | - | 20/20 | 6/7 | - |
| Table 3 min extent | 250 | 250 | - | 211 |
| Table 4 min extent | 182 | 176 | - | 195 |

Here, "subj" in the legacy column is the EXPT index; the BIDS labels are the same numbers for these subjects.
Per-subject tables: `winners.tsv` (winners and log-evidence relative to the winner, all three conditions),
`preproc_shift.tsv` (mapping displacement and EPI correlation) and `t1_compare.tsv` (T1 sanity check).
The T1 sanity check: same grid/affine in all 20 subjects; pydeface zeroed 1.8-3.7 M voxels (face/air), changed about 21-31 k
edge voxels by more than 1 unit (fractional mask), and re-quantised the rest (99th pct |diff| <= 0.008 on a 500-1077 range,
median ratio 1.000000).

## How it was run
`run_deface_test.sh` submits the whole chain:
1. `convert_t1.sbatch` builds the undefaced T1 + shadow BIDS dir.
2. Compiled `preprocess` (frozen copy of mccout) runs, along with the control run.
3. `glm` 163/165/162/161 run, then `bic` (with the main run's group mask), then `group` 163/162.
4. `summary.sbatch` runs `deface_summary.m` + `diag_extent`.

`cleanup_deface_test.sh` deletes the private work dir.
Operational note: concurrent compiled tasks raced on creating `work/atlases` (`prepare_workdir`, old binary). The failed tasks were rerun after installing a real copy; GLM results are unaffected.
