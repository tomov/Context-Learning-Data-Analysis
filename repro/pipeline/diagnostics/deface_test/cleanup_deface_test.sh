#!/bin/bash
# Delete the private deface-test work dir (undefaced T1s, staged struct.nii copies, preprocessing, GLMs) after the
# numeric results (winners.tsv, preproc_shift.tsv, t1_compare.tsv, logs summary) have been copied next to this script.
set -euo pipefail
: "${T:?export T=/path/to/deface-test work dir}"
DT=$(cd "$(dirname "$0")" && pwd)
[ -s "$DT/winners.tsv" ] || { echo "winners.tsv missing - not deleting"; exit 1; }
{ printf "sub\tsame_shape\tsame_affine\tn_vox\tn_zeroed\tn_partial\tmedian_ratio\tp99_absdiff_rest\tT1_max\n"; cat "$T"/t1cmp/sub-*.tsv; } > "$DT/t1_compare.tsv"
grep -v -E "Lmod|module|spider|TCL|#%Module|cache file|^\[?Warning|/n/gershman_ncf|^ *$" "$T"/deriv/logs/dft_summary2_*.out > "$DT/summary_log.txt" || true
rm -rf "$T"
echo "deleted $T"
