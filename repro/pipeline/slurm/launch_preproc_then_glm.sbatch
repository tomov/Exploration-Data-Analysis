#!/bin/bash
# Chained launcher: submit preprocessing (resumable array via run_pipeline.sh) and then a GLM launcher
# that starts after that array finishes (afterany) and GLMs every subject whose preprocessing is done.
#   sbatch [--dependency=afterok:<build job>] pipeline/slurm/launch_preproc_then_glm.sbatch
# UEP_BIN must point to the compiled binary to use (both stages).
#SBATCH -p fasse
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 0-00:15:00
#SBATCH -J uep_launch
set -eo pipefail
REPO_DIR=${REPO_DIR:?export REPO_DIR=/path/to/uep-repro before sbatch}
source "$REPO_DIR/pipeline/slurm/env_fasse.sh"
out=$(bash "$REPO_DIR/pipeline/run_pipeline.sh" preprocess); echo "$out"
jid=$(echo "$out" | sed -n 's/^Submitted batch job \([0-9]*\).*/\1/p' | tail -1)
sleep 2
dep=""; [[ -n "$jid" ]] && dep="--dependency=afterany:$jid"
sbatch $dep -o "$LOGDIR/after_preproc_%j.out" --export=ALL,UEP_BIN_GLM="$UEP_BIN",REPO_DIR="$REPO_DIR" \
  "$REPO_DIR/pipeline/slurm/after_preproc.sbatch"
