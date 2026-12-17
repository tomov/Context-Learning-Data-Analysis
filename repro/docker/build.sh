#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=24G
#SBATCH -t 0-03:00
#SBATCH -J con_docker
# Build the image with podman (rootless), save a docker-archive tar, convert to Apptainer .sif.
# Run on a compute node:  sbatch docker/build.sh   (requires mccout/ from pipeline/slurm/build_compiled.sbatch)
# Elsewhere: docker build -f docker/Dockerfile -t con-repro:latest .   (from the repo root)
set -euo pipefail
REPO=${REPO:?export REPO=/path/to/con-repro}
TAG=${TAG:-con-repro:r2024b}
cd "$REPO"
[ -x mccout/repro ] || { echo "mccout/repro missing - build it first"; exit 1; }
podman build -f docker/Dockerfile -t "$TAG" .
OUT_DIR=${OUT_DIR:-$REPO/docker}; mkdir -p "$OUT_DIR"
rm -f "$OUT_DIR/con-repro.tar" "$OUT_DIR/con-repro.sif"
podman save --format docker-archive -o "$OUT_DIR/con-repro.tar" "$TAG"
apptainer build "$OUT_DIR/con-repro.sif" "docker-archive://$OUT_DIR/con-repro.tar"
echo "image id: $(podman image inspect --format '{{.Id}}' "$TAG")  repo commit: $(git -C "$REPO" rev-parse --short HEAD)"
(cd "$OUT_DIR" && sha256sum con-repro.tar con-repro.sif > con-repro.sha256 && cat con-repro.sha256)
ls -lh "$OUT_DIR/con-repro.tar" "$OUT_DIR/con-repro.sif"
# smoke test: print config + verify path shadowing inside the container
# The MathWorks runtime image refuses to start until the user accepts the MATLAB Runtime license by setting
# AGREE_TO_MATLAB_RUNTIME_LICENSE=yes. That is the user's decision, so the image does not set it.
if [ "${AGREE_TO_MATLAB_RUNTIME_LICENSE:-}" = yes ]; then
  apptainer run --cleanenv --env MCR_CACHE_ROOT=/tmp/mcr_$$,AGREE_TO_MATLAB_RUNTIME_LICENSE=yes "$OUT_DIR/con-repro.sif" info
else
  echo "smoke test skipped: export AGREE_TO_MATLAB_RUNTIME_LICENSE=yes (accepting the MATLAB Runtime license) to run it"
fi
