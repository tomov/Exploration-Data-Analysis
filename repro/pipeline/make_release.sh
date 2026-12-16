#!/bin/bash
# Tier B release (for OpenNeuro derivatives): first-level contrast images + design (SPM.mat, mask) of
# the paper GLMs, group-level results, and the full neural .mat outputs. No 4D BOLD.
# Files are HARD-LINKED from DERIV_DIR (same filesystem, no extra space); tar them for upload.
#   pipeline/make_release.sh [RELEASE_DIR]     (default $DERIV_DIR/release)
set -eo pipefail
REPO_DIR=$(cd "$(dirname "$0")/.." && pwd)
source "$REPO_DIR/pipeline/slurm/env_fasse.sh"
R=${1:-$DERIV_DIR/release}
mkdir -p "$R"
for m in 45 29 67 68 69 70 71 72 36; do
  src=$DERIV_DIR/glmOutput/model$m; [[ -d $src ]] || continue
  for s in $(seq 1 31); do
    d=$src/subj$s; [[ -d $d ]] || continue
    o=$R/glmOutput/model$m/subj$s; mkdir -p "$o"
    for f in "$d"/con_*.nii "$d"/SPM.mat "$d"/mask.nii; do [[ -e $f ]] && ln -f "$f" "$o/"; done
  done
  [[ -f $src/contrasts.mat ]] && ln -f "$src/contrasts.mat" "$R/glmOutput/model$m/"
  for c in "$src"/con*/; do
    [[ -d $c ]] || continue
    o=$R/glmOutput/model$m/$(basename "$c"); mkdir -p "$o"
    for f in "$c"*; do [[ -f $f ]] && ln -f "$f" "$o/"; done
  done
done
mkdir -p "$R/work"
for f in "$DERIV_DIR"/work/*.mat "$DERIV_DIR"/work/data.csv "$DERIV_DIR"/work/data.csv.provenance.txt; do
  [[ -f $f ]] && ln -f "$f" "$R/work/"
done
[[ -d $DERIV_DIR/work/masks ]] && { mkdir -p "$R/work/masks"; ln -f "$DERIV_DIR"/work/masks/*.nii "$R/work/masks/"; }
COMMIT=$(git -C "$REPO_DIR" rev-parse --short HEAD)
rm -f "$R/README.txt"
cat > "$R/dataset_description.json" <<EOT
{
  "Name": "uep-repro: first-level contrasts, group maps and analysis results for Tomov et al. (2020) Nat Commun 11:2371",
  "BIDSVersion": "1.9.0",
  "DatasetType": "derivative",
  "GeneratedBy": [
    {
      "Name": "uep-repro",
      "Version": "$COMMIT",
      "Description": "Original analysis code (Exploration-Data-Analysis a424d28) with SPM12 r6906 + ccnl-fmri, run from this raw BIDS dataset; see code/uep-repro/README.md and PATCHES.md",
      "CodeURL": "https://github.com/tomov/Exploration-Data-Analysis/tree/repro/repro",
      "Container": {"Type": "docker", "Tag": "docker.io/tomovm/uep-repro:29a135c"}
    }
  ],
  "SourceDatasets": [{"URL": "../../"}],
  "License": "CC0"
}
EOT
cat > "$R/README" <<EOT
uep-repro tier B -- BIDS derivative of this dataset (Tomov, Truong, Hundia & Gershman 2020, Nat Commun 11:2371)
Produced by uep-repro $COMMIT (code: ../../code/uep-repro; container: ../../code/containers or docker.io/tomovm/uep-repro:29a135c).

Contents (paper GLM names -> code numbers: GLM 1 = 45, GLM 2 = 29, GLM 2A = 71, RT-only = 72, Supp Fig 9 = 67/68/69, VIFs = 36):
  glmOutput/model<m>/subj<s>/   first-level con_*.nii, SPM.mat, mask.nii (no beta, residual or 4D BOLD images)
  glmOutput/model<m>/con<k>/    group-level one-sample t-tests (spmT_0001.nii, SPM.mat, mask, ...)
  glmOutput/model<m>/contrasts.mat  contrast names, in the order of con<k>
  work/                         data.csv (rebuilt from the BIDS events), ROI masks (work/masks), and every
                                neural/behavioral result .mat written by the original analysis code
  MANIFEST.tsv                  file, bytes, sha256, producing stage, figures that use it

These are NOT BIDS-derivative file names: they are the layout and file names that the original MATLAB code
reads (glmOutput/model<m>/subj<s>, con<k>, work/<exact .mat names>). Do not rename anything here.

Use: code/uep-repro picks this directory up automatically (UEP_TIERB_DIR overrides) and copies/links what
it needs into its output directory (DERIV_DIR, default ~/uep-repro-out); nothing here is modified.
Group maps can be recomputed from the first-level contrasts with repro('con_group',m).
With the container, copy glmOutput/ and work/ into the directory mounted at /data/derivatives first.
SPM.mat files contain absolute paths of the machine that produced them; the code does not rely on them.
EOT
bash "$REPO_DIR/pipeline/make_manifest.sh" "$R"
du -sh "$R"
