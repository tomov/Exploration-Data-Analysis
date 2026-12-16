#!/bin/bash
# Chained launcher: submit with  sbatch --dependency=afterany:<preproc array job id> pipeline/slurm/after_preproc.sbatch
# Submits (resumably, via run_pipeline.sh) the first-level GLM arrays for every preprocessed subject:
# GLMs 45 29 67 68 69 71 72 and the design-only GLM 36. sbatch calls are spaced >= 1 s apart.
#SBATCH -p fasse
#SBATCH -c 1
#SBATCH --mem=1G
#SBATCH -t 0-00:15:00
#SBATCH -J uep_after_preproc
set -eo pipefail
REPO_DIR=${REPO_DIR:?export REPO_DIR=/path/to/uep-repro before sbatch}
# GLM stages use the v2 binary (built at fe678a8; selftest + verify_bids passed in deployed mode)
export UEP_BIN=${UEP_BIN_GLM:-${UEP_BIN:?export UEP_BIN=/path/to/run_uep_repro.sh}}
for m in ${GLMS:-45 29 67 68 69 71 72}; do
  bash "$REPO_DIR/pipeline/run_pipeline.sh" glm "$m"; sleep 2
done
bash "$REPO_DIR/pipeline/run_pipeline.sh" glm_design 36
