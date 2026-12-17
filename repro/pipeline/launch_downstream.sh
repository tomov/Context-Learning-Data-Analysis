#!/bin/bash
# Submit everything after preprocessing as one Slurm dependency chain (compiled binary by default).
# Requires PREPROC_DONE for the 20 paper subjects (pipeline/launch_preproc.sh). Every stage skips work
# that is already finished, so re-running this script after a failure only redoes what is missing.
#   pipeline/launch_downstream.sh [--from glm|group|betas|rsa|might|figures] [--after <preproc jobid>]
#   (--after: submit now, GLMs wait for that preprocessing job/array to finish OK; skips the PREPROC_DONE check)
#   USE_MATLAB=1 ...   use interactive MATLAB instead of mccout/repro
#
#  glm   : arrays of first-level GLMs 163,165,162,161,143 (smoothed) and 143 (unsmoothed), 20 subjects each
#  group : ccnl_fmri_con for 163 and 162 (-> masks/mask.nii, Fig 5, Tables 3/4); bic (Table 2)
#  betas : per-trial feedback-onset betas from smoothed GLM 143 (as in the original RSA) (RSA input)
#  rsa   : 22 searchlight batches -> rsa_show (group t-map, Fig 6A / Table 5)
#  might : prep + 20-subject LDA searchlight array (unsmoothed) -> classifier_behavior (Fig 6B/C; needs the RSA t-map ROIs)
#  figures: all_figures + check
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
source "$REPO/pipeline/slurm/fasse_env.sh"
FROM=glm; AFTER=""
while [ $# -gt 0 ]; do case "$1" in --from) FROM=$2; shift 2;; --after) AFTER=$2; shift 2;; *) echo "unknown arg $1"; exit 1;; esac; done
if [ "${USE_MATLAB:-0}" = 1 ]; then S=$REPO/pipeline/slurm/matlab_stage.sbatch; else S=$REPO/pipeline/slurm/compiled_stage.sbatch; fi
GOOD=$REPO/pipeline/slurm/good_subjects.txt
printf '%s\n' 01 02 04 06 10 11 12 13 14 15 17 18 21 22 23 24 25 26 27 28 > "$GOOD"
for s in $( [ -z "$AFTER" ] && cat "$GOOD" ); do
  [ -e "$DERIV_DIR/preproc/sub-$s/PREPROC_DONE" ] || { echo "sub-$s not preprocessed; run pipeline/launch_preproc.sh first"; exit 1; }
done
sub() { local j; j=$(sbatch --parsable -o "$LOG_DIR/%x_%A_%a.out" -e "$LOG_DIR/%x_%A_%a.err" "$@"); sleep 1; echo "$j"; }
dep() { [ -n "$1" ] && echo "--dependency=afterok:$1" || true; }
order=(glm group betas rsa might figures); started=0; declare -A J
for st in "${order[@]}"; do [ "$st" = "$FROM" ] && started=1; [ $started = 1 ] && J[$st]=run; done
G="$AFTER"; GRP=""; B=""; R=""; M=""
if [ "${J[glm]:-}" ]; then
  # build work/data/fmri.csv once, before the arrays start (they then find it up to date)
  BEH=$(sub -J con_behav -c 1 --mem=8G -t 0-00:30 $(dep "$AFTER") "$S" behav)
  AFTER=$BEH
  ids=()
  for m in 163 165 162 161 143; do   # 143 (smoothed) = per-trial betas for the RSA
    ids+=($(sub -J con_glm$m --array=1-20%10 -c 2 --mem=16G -t 0-04:00 $(dep "$AFTER") --export=ALL,SUBJECT_LIST=$GOOD "$S" glm $m TASK))
  done
  ids+=($(sub -J con_glm143ns --array=1-20%10 -c 2 --mem=16G -t 0-04:00 $(dep "$AFTER") --export=ALL,SUBJECT_LIST=$GOOD "$S" glm_nosmooth 143 TASK))
  G=$(IFS=:; echo "${ids[*]}"); echo "GLMs: $G"
fi
if [ "${J[group]:-}" ]; then
  g1=$(sub -J con_grp163 -c 2 --mem=16G -t 0-03:00 $(dep "$G") "$S" group 163)
  g2=$(sub -J con_grp162 -c 2 --mem=16G -t 0-03:00 $(dep "$G") "$S" group 162)
  bic=$(sub -J con_bic -c 2 --mem=24G -t 0-04:00 $(dep "$g1") "$S" bic)
  GRP="$g1:$g2:$bic"; echo "group/bic: $GRP"
fi
if [ "${J[betas]:-}" ]; then
  # the searchlight reads both trial- and feedback-onset betas; build them here, not concurrently inside the rsa tasks
  B1=$(sub -J con_betas -c 2 --mem=48G -t 0-06:00 $(dep "${GRP%%:*}") "$S" betas feedback_onset)
  B2=$(sub -J con_betas_tr -c 2 --mem=48G -t 0-06:00 $(dep "${GRP%%:*}") "$S" betas trial_onset)
  B="$B1:$B2"; echo "betas: $B"
fi
if [ "${J[rsa]:-}" ]; then
  r=$(sub -J con_rsa --array=1-22%11 -c 2 --mem=50G -t 1-00:00 $(dep "$B") "$S" rsa TASK_INDEX)
  R=$(sub -J con_rsashow -c 2 --mem=32G -t 0-04:00 $(dep "$r") "$S" rsa_show); echo "rsa: $r -> $R"
fi
if [ "${J[might]:-}" ]; then
  bn=$(sub -J con_betas_ns -c 2 --mem=48G -t 0-08:00 $(dep "${GRP%%:*}") "$S" betas feedback_onset 1)   # unsmoothed betas (classifier input)
  p=$(sub -J con_mightprep -c 2 --mem=48G -t 0-02:00 $(dep "$bn") "$S" might prep)
  a=$(sub -J con_might --array=1-20%10 -c 2 --mem=24G -t 1-00:00 --export=ALL,SUBJECT_LIST=$GOOD $(dep "$p") "$S" might TASK)
  M=$(sub -J con_clfbehav -c 2 --mem=16G -t 0-02:00 $(dep "$a${R:+:$R}") "$S" classifier_behavior); echo "might: $p -> $a -> $M"
fi
if [ "${J[figures]:-}" ]; then
  all=$(echo "$GRP:$R:$M" | sed 's/::*/:/g; s/^://; s/:$//')
  f=$(sub -J con_figs -c 2 --mem=24G -t 0-03:00 $( [ -n "$all" ] && echo "--dependency=afterany:$all" ) "$S" all_figures)
  c=$(sub -J con_check -c 1 --mem=8G -t 0-00:20 --dependency=afterany:$f "$S" check); echo "figures: $f, check: $c"
fi
