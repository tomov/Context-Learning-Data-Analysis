#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 0-06:00
# Run one repro stage with the compiled binary (no MATLAB license needed; uses the R2024b runtime).
#   sbatch [--array=1-N] compiled_stage.sbatch <stage> [args...]   (token TASK -> line N of $SUBJECT_LIST)
set -euo pipefail
source "${REPO:?export REPO=/path/to/con-repro (and BIDS_DIR, DERIV_DIR) before sbatch}/pipeline/slurm/fasse_env.sh"
module load matlab/R2024b-fasrc01 >/dev/null 2>&1
MCR=${MCR_ROOT:-$(dirname "$(dirname "$(readlink -f "$(which matlab)")")")}
BIN=${REPRO_BIN:-$REPO/mccout/run_repro.sh}
args=()
for a in "$@"; do
  if [ "$a" = "TASK_INDEX" ]; then a=$SLURM_ARRAY_TASK_ID; fi
  if [ "$a" = "TASK" ]; then a=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SUBJECT_LIST:-$REPO/pipeline/slurm/subjects.txt}"); fi
  args+=("$a")
done
echo "host=$(hostname) job=${SLURM_JOB_ID:-} task=${SLURM_ARRAY_TASK_ID:-} bin=$BIN args=${args[*]}"
mkdir -p "$MCR_CACHE_ROOT"
"$BIN" "$MCR" "${args[@]}"
rm -rf "$MCR_CACHE_ROOT"
