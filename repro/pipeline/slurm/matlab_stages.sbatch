#!/bin/bash
# Run one or more repro stages with interactive MATLAB (license needed), each in a fresh MATLAB process.
# usage: sbatch [sbatch opts] matlab_stages.sbatch "'preprocess',1" "'glm',45,1"
# STOP_ON_ERROR=0 keeps going after a failing stage (exit code = last failure).
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 1-00:00:00
#SBATCH -J uep_matlab
set -o pipefail
rc_all=0
source "${REPO_DIR:?export REPO_DIR=/path/to/uep-repro before sbatch}/pipeline/slurm/env_fasse.sh"
module load matlab/R2024b-fasrc01 >/dev/null 2>&1
export NCPU=${SLURM_CPUS_PER_TASK:-1}
for a in "$@"; do
  echo "=== $(date) repro($a)"
  # restoredefaultpath: neutralise any personal startup.m; setup_paths then adds only repo + SPM
  matlab -nodisplay -batch "restoredefaultpath; addpath('$REPO_DIR'); repro($a)"; rc=$?
  echo "=== $(date) done repro($a) exit=$rc"
  (( rc != 0 )) && rc_all=$rc
  if (( rc != 0 )) && [[ "${STOP_ON_ERROR:-1}" == 1 ]]; then exit $rc; fi
done
exit $rc_all
