#!/bin/bash
# Deface isolation test for CON Table 2: re-run preprocessing + GLMs 163/165/162/161 + BIC (+ group 163/162 for the
# Tables 3/4 extents) on the paper's 20 subjects with the T1w re-converted from DICOM WITHOUT pydeface, everything
# else identical (same BOLD files, same compiled binary, same group mask for the BIC). Plus a control: sub-10 re-run
# with the published defaced T1w and the same binary (must reproduce the main run).
# The undefaced T1s are private (identifiable): they live only in $T and are deleted by cleanup_deface_test.sh.
#   T=/private/work/dir MAIN_DERIV=/path/to/main/DERIV_DIR BIDS_REAL=/path/to/BIDS/CON DICOM_ROOT=... BIDS_MAP=... \
#   pipeline/diagnostics/deface_test/run_deface_test.sh
set -euo pipefail
DT=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$DT/../../.." && pwd)
: "${T:?}" "${MAIN_DERIV:?}" "${BIDS_REAL:?}" "${DICOM_ROOT:?}" "${BIDS_MAP:?}"
export T BIDS_REAL DICOM_ROOT BIDS_MAP DT_DIR=$DT REPO
export DCM2NIIX=${DCM2NIIX:-/n/sw/ncf/apps/dcm2niix/1.0.20200331/bin/dcm2niix} PY=${PY:-$HOME/uep_download/bidsenv/bin/python}
GOOD=$T/good_subjects.txt; printf '%s\n' 01 02 04 06 10 11 12 13 14 15 17 18 21 22 23 24 25 26 27 28 > "$GOOD"
mkdir -p "$T/bids" "$T/t1cmp" "$T/deriv/logs" "$T/deriv/work/masks" "$T/deriv_ctrl/logs"
# shadow BIDS: top-level files + non-test subjects as symlinks; test subjects get func -> real, anat = undefaced (job)
for f in "$BIDS_REAL"/*; do b=$(basename "$f"); case "$b" in sub-*|derivatives|code) ;; *) ln -sfn "$f" "$T/bids/$b";; esac; done
for d in "$BIDS_REAL"/sub-*; do s=${d##*/sub-}; grep -qx "$s" "$GOOD" || ln -sfn "$d" "$T/bids/sub-$s"; done
# frozen copy of the compiled binary (the repo's mccout may be rebuilt meanwhile)
[ -x "$T/mccout/run_repro.sh" ] || cp -a "$REPO/mccout" "$T/mccout"
# BIC within the SAME group mask as the main run (isolates the T1 effect)
cp "$MAIN_DERIV/work/masks/mask.nii" "$T/deriv/work/masks/mask.nii"
export REPRO_BIN=$T/mccout/run_repro.sh CON_USE_CACHE=0
unset CON_TIERB_DIR
ST=$REPO/pipeline/slurm/compiled_stage.sbatch
sub() { local j; j=$(sbatch --parsable "$@"); sleep 1; echo "$j"; }
L=$T/deriv/logs
C=$(sub -J dft_t1 --array=1-20%10 -o "$L/%x_%A_%a.out" -e "$L/%x_%A_%a.err" --export=ALL,SUBJECT_LIST=$GOOD "$DT/convert_t1.sbatch")
U="BIDS_DIR=$T/bids,DERIV_DIR=$T/deriv,LOG_DIR=$L"
P=$(sub -J dft_pre --array=1-20%7 -c 4 --mem=24G -t 0-03:00 -o "$L/%x_%A_%a.out" -e "$L/%x_%A_%a.err" --dependency=afterok:$C \
      --export=ALL,$U,SUBJECT_LIST=$GOOD "$ST" preprocess TASK)
K=$(sub -J dft_ctrl -c 4 --mem=24G -t 0-03:00 -o "$T/deriv_ctrl/logs/%x_%j.out" -e "$T/deriv_ctrl/logs/%x_%j.err" \
      --export=ALL,BIDS_DIR=$BIDS_REAL,DERIV_DIR=$T/deriv_ctrl,LOG_DIR=$T/deriv_ctrl/logs "$ST" preprocess 10)
BEH=$(sub -J dft_behav -c 1 --mem=8G -t 0-00:30 -o "$L/%x_%j.out" -e "$L/%x_%j.err" --export=ALL,$U "$ST" behav)
ids=()
for m in 163 165 162 161; do
  ids+=($(sub -J dft_glm$m --array=1-20%5 -c 2 --mem=16G -t 0-04:00 -o "$L/%x_%A_%a.out" -e "$L/%x_%A_%a.err" \
      --dependency=afterok:$P:$BEH --export=ALL,$U,SUBJECT_LIST=$GOOD "$ST" glm $m TASK))
done
G=$(IFS=:; echo "${ids[*]}")
B=$(sub -J dft_bic -c 2 --mem=24G -t 0-02:00 -o "$L/%x_%j.out" -e "$L/%x_%j.err" --dependency=afterok:$G --export=ALL,$U "$ST" bic)
g1=$(sub -J dft_grp163 -c 2 --mem=16G -t 0-03:00 -o "$L/%x_%j.out" -e "$L/%x_%j.err" --dependency=afterok:$B --export=ALL,$U "$ST" group 163)
g2=$(sub -J dft_grp162 -c 2 --mem=16G -t 0-03:00 -o "$L/%x_%j.out" -e "$L/%x_%j.err" --dependency=afterok:$B --export=ALL,$U "$ST" group 162)
S=$(sub -J dft_summary -c 2 --mem=16G -t 0-01:00 -o "$L/%x_%j.out" -e "$L/%x_%j.err" --dependency=afterany:$g1:$g2:$K \
      --export=ALL,$U,MAIN_DERIV=$MAIN_DERIV "$DT/summary.sbatch")
echo "convert $C | preproc $P | control $K | behav $BEH | glm $G | bic $B | group $g1 $g2 | summary $S" | tee "$T/jobs.txt"
