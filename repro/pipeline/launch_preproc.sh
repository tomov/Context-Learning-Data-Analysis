#!/bin/bash
# Resumable launcher: submit SPM preprocessing (compiled binary) as one Slurm array for every subject
# that (a) has complete BIDS imaging (T1w + all BOLD runs with sidecars, nothing modified in the last
# 10 min), (b) has no preproc/sub-XX/PREPROC_DONE, and (c) is not already queued/running from an
# earlier launch. Safe to re-run any time (e.g. after more BIDS subjects finish converting).
#   pipeline/launch_preproc.sh            # submit
#   pipeline/launch_preproc.sh --dry-run  # only show what would be submitted
#   USE_MATLAB=1 pipeline/launch_preproc.sh   # interactive MATLAB instead of the compiled binary
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
source "$REPO/pipeline/slurm/fasse_env.sh"
DRY=0; [ "${1:-}" = "--dry-run" ] && DRY=1
LEDGER=$DERIV_DIR/logs/preproc_submitted.tsv     # label <TAB> jobid_task
mkdir -p "$DERIV_DIR/logs" "$DERIV_DIR/preproc"
: >> "$LEDGER"
# one squeue call per launch (FASRC polling policy): ids of my pending/running jobs
ACTIVE=$(squeue -u "$USER" -h -o %i 2>/dev/null | tr '\n' ' ' || true)
labels=(01 02 03 04 05 06 07 08 09 10 11 12 13 14 15 17 18 21 22 23 24 25 26 27 28)
nruns=(9 9 5 9 9 9 9 9 6 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9 9)
todo=()
now=$(date +%s)
for i in "${!labels[@]}"; do
  s=${labels[$i]}; n=${nruns[$i]}; d=$BIDS_DIR/sub-$s
  if [ -e "$DERIV_DIR/preproc/sub-$s/PREPROC_DONE" ]; then echo "sub-$s: done"; continue; fi
  prev=$(awk -v s="$s" '$1==s{j=$2} END{print j}' "$LEDGER")
  if [ -n "$prev" ]; then
    base=${prev%%_*}
    if echo " $ACTIVE " | grep -q -e " $prev " -e " ${base}_\[" -e " $base "; then echo "sub-$s: queued/running ($prev)"; continue; fi
  fi
  files=("$d/anat/sub-${s}_T1w.nii.gz")
  for r in $(seq 1 "$n"); do
    b=$(printf '%s/func/sub-%s_task-contextlearning_run-%02d_bold' "$d" "$s" "$r")
    files+=("$b.nii.gz" "$b.json")
  done
  ok=1; newest=0
  for f in "${files[@]}"; do
    if [ ! -s "$f" ]; then ok=0; break; fi
    m=$(stat -c %Y "$f"); [ "$m" -gt "$newest" ] && newest=$m
  done
  if [ $ok = 0 ]; then echo "sub-$s: BIDS incomplete, skip"; continue; fi
  if [ $((now - newest)) -lt 600 ]; then echo "sub-$s: BIDS files modified <10 min ago, skip"; continue; fi
  todo+=("$s")
done
if [ ${#todo[@]} -eq 0 ]; then echo "nothing to submit"; exit 0; fi
list=$DERIV_DIR/logs/preproc_subjects_$(date +%Y%m%d_%H%M%S).txt
printf '%s\n' "${todo[@]}" > "$list"
echo "to submit (${#todo[@]}): ${todo[*]}  -> $list"
[ $DRY = 1 ] && exit 0
if [ "${USE_MATLAB:-0}" = 1 ]; then script=$REPO/pipeline/slurm/matlab_stage.sbatch; else script=$REPO/pipeline/slurm/compiled_stage.sbatch; fi
jid=$(sbatch --parsable -o "$LOG_DIR/%x_%A_%a.out" -e "$LOG_DIR/%x_%A_%a.err" -J con_preproc --array=1-${#todo[@]}%${MAX_PARALLEL:-10} -c 4 --mem=${PREPROC_MEM:-24G} -t 0-08:00 \
      --export=ALL,SUBJECT_LIST=$list "$script" preprocess TASK)
for k in "${!todo[@]}"; do printf '%s\t%s_%d\n' "${todo[$k]}" "$jid" $((k + 1)) >> "$LEDGER"; done
echo "submitted array $jid"
