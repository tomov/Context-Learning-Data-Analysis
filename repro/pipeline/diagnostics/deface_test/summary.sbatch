#!/bin/bash
# Deface test, last step: winners/PXP/preproc-shift summary (deface_summary.m) + Tables 3/4 extents (diag_extent.m)
# on the undefaced run. Interactive MATLAB (diagnostics are not in the compiled binary).
#SBATCH -p fasse
set -euo pipefail
module load matlab/R2024b-fasrc01 >/dev/null 2>&1
export SPM_DIR=$REPO/deps/spm12 NCPU=2
cd "$REPO"
matlab -nodisplay -batch "cd('$REPO'); setup_paths; addpath('pipeline/diagnostics'); addpath('$DT_DIR'); \
  deface_summary('$MAIN_DERIV', '$DERIV_DIR', '$T/deriv_ctrl', '$DT_DIR'); diag_extent"
echo SUMMARY_DONE
