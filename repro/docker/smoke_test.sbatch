#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 0-01:00
#SBATCH -J con_sif_smoke
# Container smoke test: tier A (behavioral figures + check) inside the .sif, no MATLAB license.
# Requires accepting the MATLAB Runtime license at run time: sbatch --export=ALL,AGREE_TO_MATLAB_RUNTIME_LICENSE=yes ...
set -euo pipefail
REPO=${REPO:?export REPO=/path/to/con-repro}
OUT=${OUT:?export OUT=/path/to/empty output dir}
[ "${AGREE_TO_MATLAB_RUNTIME_LICENSE:-}" = yes ] || { echo "set AGREE_TO_MATLAB_RUNTIME_LICENSE=yes"; exit 1; }
mkdir -p "$OUT"
run() { apptainer run --cleanenv -B "$OUT":/out \
  --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes,BEHAV_SOURCE=csv,MCR_CACHE_ROOT=/tmp/mcr_$SLURM_JOB_ID \
  "${SIF:-$REPO/docker/con-repro.sif}" "$@"; }
run info
run all_figures
run check
ls -l "$OUT/figures"
