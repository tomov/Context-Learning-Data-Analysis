#!/bin/bash
# Package cached intermediates (run on a compute node or with small I/O; uses only cp/gzip/sha256sum).
#   tier A -> $REPO/artifacts/tmaps/   group t-maps (+ masks) the brain figures/tables read directly (nii.gz)
#   tier B -> $DERIV_DIR/release/       per-subject first-level con images of the paper GLMs + masks,
#                                       Searchmight accuracy maps, so users can skip preprocessing + first level
# Both get a MANIFEST.tsv (file, size, sha256, produced_by, used_by).
set -euo pipefail
export REPO=${REPO:-$(cd "$(dirname "$0")/.." && pwd)}
source "$REPO/pipeline/slurm/fasse_env.sh"
G=$DERIV_DIR/glmOutput; W=$DERIV_DIR/work
A=$REPO/artifacts/tmaps; R=$DERIV_DIR/release
mkdir -p "$A" "$R"
manifest() { # dir produced_by used_by files...
  local d=$1 p=$2 u=$3; shift 3
  for f in "$@"; do printf '%s\t%s\t%s\t%s\t%s\n' "${f#$d/}" "$(stat -c %s "$f")" "$(sha256sum "$f" | cut -c1-64)" "$p" "$u"; done
}
# ---- tier A ----
echo -e "file\tsize_bytes\tsha256\tproduced_by\tused_by" > "$A/MANIFEST.tsv"
for m in 163 162; do
  for c in "$G/model$m"/con*; do
    [ -f "$c/spmT_0001.nii" ] || continue
    o="$A/model${m}_$(basename "$c")"; mkdir -p "$o"
    gzip -c "$c/spmT_0001.nii" > "$o/spmT_0001.nii.gz"
    [ -f "$c/mask.nii" ] && gzip -c "$c/mask.nii" > "$o/mask.nii.gz"
    cp "$c/SPM.mat" "$o/SPM.mat"   # group design: needed for cluster correction / peak tables
    manifest "$A" "repro group $m" "Fig 5, Tables 3/4" "$o"/* >> "$A/MANIFEST.tsv"
  done
  [ -f "$G/model$m/contrasts.mat" ] && cp "$G/model$m/contrasts.mat" "$A/model${m}_contrasts.mat"
done
t=$W/rdms/M1M2M1_4mm/searchlight_tmap_posterior_feedback_onset.nii
if [ -f "$t" ]; then
  mkdir -p "$A/rsa"; gzip -c "$t" > "$A/rsa/searchlight_tmap_posterior_feedback_onset.nii.gz"
  manifest "$A" "repro rsa_show" "Fig 6A, Table 5" "$A/rsa/"*.nii.gz >> "$A/MANIFEST.tsv"
fi
[ -f "$W/masks/mask.nii" ] && { gzip -c "$W/masks/mask.nii" > "$A/group_mask.nii.gz"; manifest "$A" "repro group 163" "betas/RSA/BIC" "$A/group_mask.nii.gz" >> "$A/MANIFEST.tsv"; }
# ---- tier B ----
echo -e "file\tsize_bytes\tsha256\tproduced_by\tused_by" > "$R/MANIFEST.tsv"
for m in 163 165 162 161; do
  for s in "$G/model$m"/subj*; do
    [ -d "$s" ] || continue
    o="$R/glmOutput/model$m/$(basename "$s")"; mkdir -p "$o"
    for f in "$s"/con_*.nii "$s"/mask.nii "$s"/ResMS.nii; do [ -f "$f" ] && gzip -c "$f" > "$o/$(basename "$f").gz"; done
    cp "$s/SPM.mat" "$o/" 2>/dev/null || true
    manifest "$R" "repro glm $m" "group stats, BIC (Table 2)" "$o"/* >> "$R/MANIFEST.tsv"
  done
done
if ls "$W"/might/lda_shrinkage_accuracy_*use_nosmooth=1*.nii >/dev/null 2>&1; then
  mkdir -p "$R/might"
  for f in "$W"/might/lda_shrinkage_accuracy_*use_nosmooth=1*.nii; do gzip -c "$f" > "$R/might/$(basename "$f").gz"; done
  manifest "$R" "repro might" "Fig 6B/C (classifier_behavior)" "$R"/might/* >> "$R/MANIFEST.tsv"
fi
COMMIT=$(git -C "$REPO" rev-parse --short HEAD)
cat > "$R/dataset_description.json" <<EOT
{
  "Name": "con-repro: first-level contrasts and Searchmight maps for Tomov, Dorfman & Gershman (2018) J Neurosci 38(32):7143-7157",
  "BIDSVersion": "1.9.0",
  "DatasetType": "derivative",
  "GeneratedBy": [
    {
      "Name": "con-repro",
      "Version": "$COMMIT",
      "Description": "Original analysis code (Context-Learning-Data-Analysis ccf670e) with SPM12 r6906 + ccnl-fmri e20482b, run from this raw BIDS dataset; see code/con-repro/README.md and PATCHES.md",
      "CodeURL": "https://github.com/tomov/Context-Learning-Data-Analysis/tree/repro/repro",
      "Container": {"Type": "docker", "Tag": "docker.io/tomovm/con-repro"}
    }
  ],
  "SourceDatasets": [{"URL": "../../"}],
  "License": "CC0"
}
EOT
cat > "$R/README" <<EOT
con-repro tier B -- BIDS derivative of this dataset (Tomov, Dorfman & Gershman 2018, J Neurosci 38:7143)
Produced by con-repro $COMMIT (code: ../../code/con-repro; container: ../../code/containers or docker.io/tomovm/con-repro).

Contents (paper GLM names -> code numbers: GLM 1 = 163, GLM 2 = 165, GLM 3 = 162, GLM 4 = 161;
subj<k> = position k in the original 25-subject list: 1-15 = sub-01..15, 16 = sub-17, 17 = sub-18, 18-25 = sub-21..28):
  glmOutput/model<m>/subj<k>/  first-level con_*.nii.gz, ResMS.nii.gz, mask.nii.gz, SPM.mat
                               (no beta, residual or 4D BOLD images)
  might/                       per-subject Searchmight LDA accuracy maps (unsmoothed GLM 143 betas), Fig 6B/C
  MANIFEST.tsv                 file, bytes, sha256, producing stage, figures/tables that use it

These are NOT BIDS-derivative file names: they are the layout and file names that the original MATLAB code
reads (glmOutput/model<m>/subj<k>, might/<exact names>). Do not rename anything here.

Use: code/con-repro picks this directory up automatically (CON_TIERB_DIR overrides) and gunzips what it needs
into its output directory (DERIV_DIR, default ~/con-repro-out); nothing here is modified. From it,
repro('group',163), repro('group',162), repro('bic') and repro('classifier_behavior') run without preprocessing
or first-level GLMs (Fig 5, Tables 2-4, Fig 6B/C recomputed). Group t-maps and the RSA t-map are tier A
(code/con-repro/artifacts/tmaps). SPM.mat files contain absolute paths of the machine that produced them; the
code only reads the design matrix and contrast names from them.
EOT
du -sh "$A" "$R"
