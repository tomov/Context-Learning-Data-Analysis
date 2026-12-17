#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 0-02:00
#SBATCH -J con_mcc
# Compile repro.m -> $REPO/mccout/repro with mcc (MATLAB Compiler), then smoke-test the binary.
set -euo pipefail
source "${REPO:?export REPO=/path/to/con-repro (and BIDS_DIR, DERIV_DIR) before sbatch}/pipeline/slurm/fasse_env.sh"
module load matlab/R2024b-fasrc01 >/dev/null 2>&1
cd "$REPO"
OUT=${MCC_OUT:-$REPO/mccout}
matlab -nodisplay -batch "addpath('$REPO','$REPO/pipeline'); build_compiled('$OUT')"
MR=$(dirname $(dirname $(readlink -f $(which matlab))))
echo "MATLAB root for runtime: $MR"
"$OUT/run_repro.sh" "$MR" info
