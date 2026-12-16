#!/bin/bash
# One array task = one subject. Runs the compiled binary (MATLAB Runtime; no license needed).
# usage (normally via pipeline/run_pipeline.sh): sbatch --array=1,2,5 compiled_task.sbatch preprocess
#                                                sbatch --array=1-31 compiled_task.sbatch glm 45
#SBATCH -p fasse
#SBATCH -c 2
#SBATCH --mem=24G
#SBATCH -t 0-16:00:00
#SBATCH -J uep_task
set -eo pipefail
source "${REPO_DIR:?export REPO_DIR=/path/to/uep-repro before sbatch}/pipeline/slurm/env_fasse.sh"
export NCPU=${SLURM_CPUS_PER_TASK:-1}
# private, node-local CTF extraction cache (parallel tasks must not share one)
export MCR_CACHE_ROOT=${TMPDIR:-/tmp}/mcr_${USER}_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID:-0}
mkdir -p "$MCR_CACHE_ROOT"; trap 'rm -rf "$MCR_CACHE_ROOT"' EXIT
S=${SLURM_ARRAY_TASK_ID:?must be an array job (task id = subject)}
STAGE=$1; shift
echo "=== $(date) host=$(hostname) stage=$STAGE args=$* subj=$S bin=$UEP_BIN"
case "$STAGE" in
  preprocess) "$UEP_BIN" "$MCR_ROOT" preprocess "$S" ;;
  glm)        "$UEP_BIN" "$MCR_ROOT" glm "$1" "$S" ;;
  *)          "$UEP_BIN" "$MCR_ROOT" "$STAGE" "$@" "$S" ;;
esac
echo "=== $(date) finished"
