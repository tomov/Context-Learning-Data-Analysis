# Environment for running the CON reproduction on Harvard FASSE (source this file).
# Set REPO, BIDS_DIR and DERIV_DIR in your environment first (nothing here is site-specific except the
# module names used by the .sbatch scripts); Slurm logs go to $DERIV_DIR/logs.
export REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}
export BIDS_DIR=${BIDS_DIR:?export BIDS_DIR=/path/to/BIDS dataset}
export DERIV_DIR=${DERIV_DIR:?export DERIV_DIR=/path/to/output dir}
export LOG_DIR=${LOG_DIR:-$DERIV_DIR/logs}; mkdir -p "$LOG_DIR"
export SPM_DIR=$REPO/deps/spm12
export ARTIFACT_DIR=$REPO/artifacts
export NCPU=${SLURM_CPUS_PER_TASK:-1}
export MCR_CACHE_ROOT=${TMPDIR:-/tmp}/mcr_cache_${USER}_${SLURM_JOB_ID:-0}
