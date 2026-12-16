#!/bin/bash
# Array over the long neural analyses (each its own MATLAB session):
#   task 1-6 = repro('neural','decoder',k), task 7 = repro('neural','residuals')
# Needs: repro('con',45), repro('con',29), repro('neural','masks') done.
#   sbatch --array=1-4,6,7 pipeline/slurm/neural_array.sbatch; then (afterok) --array=5
# Task 5 (both-ROI decoder) saves its results first, then loads the outputs of tasks 1 and 4 for two
# extra likelihood-ratio printouts; run it after 1 and 4 or it exits 1 after saving.
#SBATCH -p fasse
#SBATCH -c 2
#SBATCH --mem=48G
#SBATCH -t 1-00:00:00
#SBATCH -J uep_neural
REPO_DIR=${REPO_DIR:?export REPO_DIR=/path/to/uep-repro before sbatch}
k=${SLURM_ARRAY_TASK_ID:?array job}
if (( k <= 6 )); then a="'neural','decoder',$k"; else a="'neural','residuals'"; fi
exec bash "$REPO_DIR/pipeline/slurm/matlab_stages.sbatch" "$a"
