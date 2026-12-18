#!/bin/bash
# Deface test, step 1: undefaced T1w for one good subject (array over good_subjects.txt) + shadow BIDS dir.
#SBATCH -p fasse
#SBATCH -c 1
#SBATCH --mem=4G
#SBATCH -t 0-00:30
set -euo pipefail
: "${T:?export T=/path/to/private deface-test work dir}" "${BIDS_REAL:?}" "${DICOM_ROOT:?}" "${BIDS_MAP:?}"
H=${DT_DIR:?export DT_DIR=<repo>/pipeline/diagnostics/deface_test}
L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SUBJECT_LIST:?}")
SESS=$(awk -v s="$L" '$1=="CON" && $3==s{print $2}' "$BIDS_MAP")
export DCM2NIIX=${DCM2NIIX:-dcm2niix}
PY=${PY:-python}
mkdir -p "$T/bids/sub-$L/anat"
ln -sfn "$BIDS_REAL/sub-$L/func" "$T/bids/sub-$L/func"
OUT=$T/bids/sub-$L/anat/sub-${L}_T1w.nii.gz
$PY -I "$H/convert_t1.py" "$DICOM_ROOT/$SESS/RAW" "$OUT"
$PY -I "$H/compare_t1.py" "sub-$L" "$BIDS_REAL/sub-$L/anat/sub-${L}_T1w.nii.gz" "$OUT" > "$T/t1cmp/sub-$L.tsv"
cat "$T/t1cmp/sub-$L.tsv"
