#!/bin/bash
# Run one repro stage with interactive MATLAB (needs a license seat).
#   sbatch [--array=...] matlab_stage.sbatch <stage> [args...]
# If submitted as an array, the literal token TASK in the args is replaced by the BIDS label
# of the SLURM_ARRAY_TASK_ID-th line of $SUBJECT_LIST (default: one label per line in subjects.txt).
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 0-08:00
set -euo pipefail
source "${REPO:?export REPO=/path/to/con-repro (and BIDS_DIR, DERIV_DIR) before sbatch}/pipeline/slurm/fasse_env.sh"
module load matlab/R2024b-fasrc01 >/dev/null 2>&1
args=()
for a in "$@"; do
  if [ "$a" = "TASK_INDEX" ]; then a=$SLURM_ARRAY_TASK_ID; fi
  if [ "$a" = "TASK" ]; then a=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SUBJECT_LIST:-$REPO/pipeline/slurm/subjects.txt}"); fi
  args+=("'$a'")
done
margs=$(IFS=,; echo "${args[*]}")
echo "host=$(hostname) job=${SLURM_JOB_ID:-} task=${SLURM_ARRAY_TASK_ID:-} args=$margs"
cd "$REPO"
matlab -nodisplay -batch "cd('$REPO'); repro($margs)"
