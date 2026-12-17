#!/bin/bash
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 0-04:00
#SBATCH -J con_dstest
# End-to-end test of the OpenNeuro dataset route in the user's own MATLAB, with NO environment variables:
#   <TEST_ROOT>/ds/                       dataset_description.json + sub-* (symlinks to $BIDS_SRC)
#   <TEST_ROOT>/ds/code/con-repro/        git archive of HEAD (minus STATUS.md) + deps/spm12
#   <TEST_ROOT>/ds/derivatives/con-repro  -> $TIERB_SRC (tier B, read-only use)
#   HOME=<TEST_ROOT>/home                 so the default output dir ~/con-repro-out lands inside the test root
# Runs tier B group stats + BIC + classifier_behavior, all figures and check.
# usage: REPO=... BIDS_SRC=... TIERB_SRC=... TEST_ROOT=... sbatch -o <log> tests/dataset_layout_test.sbatch
set -euo pipefail
: "${REPO:?}" "${BIDS_SRC:?}" "${TIERB_SRC:?}" "${TEST_ROOT:?}"
module load matlab/R2024b-fasrc01 >/dev/null 2>&1
DS=$TEST_ROOT/ds
mkdir -p "$DS/code/con-repro" "$DS/derivatives" "$TEST_ROOT/home"
cp "$BIDS_SRC/dataset_description.json" "$DS/"
for f in "$BIDS_SRC"/sub-* "$BIDS_SRC"/participants.* "$BIDS_SRC"/task-*; do [ -e "$f" ] && ln -sfn "$f" "$DS/$(basename "$f")"; done
git -C "$REPO" archive HEAD | tar -x -C "$DS/code/con-repro"
rm -f "$DS/code/con-repro/STATUS.md"
mkdir -p "$DS/code/con-repro/deps"
[ -d "$DS/code/con-repro/deps/spm12" ] || cp -r "$REPO/deps/spm12" "$DS/code/con-repro/deps/spm12"
ln -sfn "$TIERB_SRC" "$DS/derivatives/con-repro"
unset BIDS_DIR DERIV_DIR FIG_DIR ARTIFACT_DIR SPM_DIR CON_TIERB_DIR BEHAV_SOURCE CON_USE_CACHE
export HOME=$TEST_ROOT/home
cd "$DS/code/con-repro"
echo "commit $(git -C "$REPO" rev-parse --short HEAD); dataset $DS"
matlab -nodisplay -batch "addpath(pwd); repro('info'); repro('group',163); repro('group',162); repro('bic'); repro('classifier_behavior'); repro('all_figures'); repro('check')"
ls -la "$HOME/con-repro-out" "$HOME/con-repro-out/figures" | head -60
