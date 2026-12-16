#!/bin/bash
# Compile repro.m into a standalone binary (MATLAB Compiler; needs a MATLAB license at build time only).
# Run on a compute node:  sbatch -p fasse -c 4 --mem 16G -t 1:00:00 pipeline/build_compiled.sh [OUTDIR]
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 0-01:30:00
#SBATCH -J uep_mcc
set -eo pipefail
REPO_DIR=${REPO_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
OUT=${1:-$REPO_DIR/build/uep_repro}
SPM_SRC=${SPM_DIR:-$REPO_DIR/external/spm12}
BUILD=$(dirname "$OUT")/spm12_compile
module load matlab/R2024b-fasrc01 >/dev/null 2>&1 || true
mkdir -p "$OUT" "$BUILD"
# 1) pruned SPM copy: FieldTrip and SPM toolboxes are not used by this paper and
#    would shadow Statistics Toolbox functions (e.g. FieldTrip's binopdf/tcdf) inside the CTF.
#    Repo code is added with -I (dependency analysis picks only what repro.m reaches; some unused
#    files of the original repo do not even parse).
rsync -a --delete --exclude '/external/fieldtrip/' --exclude '/toolbox/*' \
      --exclude '/man/' --exclude '*.mexw*' --exclude '*.mexmaci64' "$SPM_SRC/" "$BUILD/"
mkdir -p "$BUILD/toolbox"
cat > "$BUILD/config/spm_cfg_static_tools.m" <<'EOM'
function values = spm_cfg_static_tools
% Static listing of batch configuration files in the SPM toolbox folder (none bundled)
values = {};
EOM
cp "$BUILD/Contents.m" "$BUILD/Contents.txt"
# 2) dump batch configuration (needed by spm_jobman in deployed mode) + compile, without personal startup.m
cd "$REPO_DIR"
matlab -nodisplay -batch "restoredefaultpath; addpath('$BUILD'); addpath(fullfile('$BUILD','config')); addpath(fullfile('$BUILD','matlabbatch')); spm('defaults','fmri'); spm_jobman('initcfg'); cfg_util('dumpcfg'); \
  mcc('-m','-v','-N','-p','stats','-p','images','-R','-nodisplay', '-o','uep_repro','-d','$OUT', \
      '-a','$BUILD', '-a','$REPO_DIR/external/ccnl-fmri/atlases', '-I','$REPO_DIR/code', '-I','$REPO_DIR/external/ccnl-fmri', '-I','$REPO_DIR/external/mfit', \
      '-I','$REPO_DIR/external/helper', '-I','$REPO_DIR/external/misc', '-I','$REPO_DIR/pipeline', '-I','$REPO_DIR/figures_code', \
      '-I','$REPO_DIR', '$REPO_DIR/repro.m')"
echo "Built: $OUT/run_uep_repro.sh  (usage: run_uep_repro.sh <MATLAB_or_MCR_root> <stage> [args...])"
git -C "$REPO_DIR" rev-parse HEAD > "$OUT/REPO_COMMIT" 2>/dev/null || true
