#!/bin/bash
# Resumable Slurm launcher for per-subject stages using the compiled binary.
# Safe to re-run at any time: subjects that are finished (marker file), already queued/running,
# or whose BIDS data are incomplete are skipped.
#
#   pipeline/run_pipeline.sh preprocess            # all subjects with complete BIDS (8+ BOLD runs + T1w)
#   pipeline/run_pipeline.sh glm 45                # all preprocessed subjects lacking GLM 45
#   pipeline/run_pipeline.sh glm 45 --dry-run
#   pipeline/run_pipeline.sh glm_design 36         # design matrices only (VIFs, Supp Fig 8)
#   MAXPAR=10 pipeline/run_pipeline.sh preprocess  # limit concurrent tasks (default 31)
#
# Environment: see pipeline/slurm/env_fasse.sh (BIDS_DIR, DERIV_DIR, UEP_BIN, MCR_ROOT, LOGDIR).
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
export REPO_DIR=${REPO_DIR:-$(dirname "$HERE")}
source "$HERE/slurm/env_fasse.sh"
STAGE=$1; shift || true
MODEL=""; [[ "$STAGE" == glm || "$STAGE" == glm_design ]] && { MODEL=$1; shift; }
DRY=0; [[ "${1:-}" == --dry-run ]] && DRY=1
MAXPAR=${MAXPAR:-31}
[[ -x "$UEP_BIN" ]] || { echo "compiled binary not found: $UEP_BIN (build with pipeline/build_compiled.sh)"; exit 1; }

# one squeue call: which subjects of this stage are already queued/running?
JOBNAME="uep_${STAGE}${MODEL}"
ACTIVE=$(squeue -u "$USER" -h -r -n "$JOBNAME" -o "%K" 2>/dev/null | sort -u | tr '\n' ' ' || true)

count() { local n=0 f; for f in "$@"; do [[ -e "$f" ]] && n=$((n+1)); done; echo $n; }
todo=()
for s in $(seq 1 31); do
  sub=$(printf "sub-%02d" $s)
  pre="$DERIV_DIR/subjects/$sub/preproc"
  if [[ " $ACTIVE " == *" $s "* ]]; then echo "$sub: queued/running"; continue; fi
  case "$STAGE" in
    preprocess)
      [[ -f "$pre/.preproc_done" ]] && { echo "$sub: done"; continue; }
      nb=$(count "$BIDS_DIR/$sub/func/"*_bold.nii.gz)
      nt=$(count "$BIDS_DIR/$sub/anat/"*_T1w.nii.gz)
      if (( nb < 8 || nt < 1 )); then echo "$sub: BIDS incomplete (bold=$nb T1w=$nt) - skip"; continue; fi
      ;;
    glm)
      [[ -f "$DERIV_DIR/glmOutput/model$MODEL/subj$s/.glm_done" ]] && { echo "$sub: done"; continue; }
      [[ -f "$pre/.preproc_done" ]] || { echo "$sub: not preprocessed - skip"; continue; }
      ;;
    glm_design)
      [[ -f "$DERIV_DIR/glmOutput/model$MODEL/subj$s/.design_done" ]] && { echo "$sub: done"; continue; }
      [[ -f "$pre/.preproc_done" ]] || { echo "$sub: not preprocessed - skip"; continue; }
      ;;
    *) echo "unknown stage $STAGE"; exit 1 ;;
  esac
  todo+=($s)
done
if (( ${#todo[@]} == 0 )); then echo "Nothing to submit."; exit 0; fi
list=$(IFS=,; echo "${todo[*]}")
case "$STAGE" in
  preprocess) RES="-c 2 --mem=32G -t 0-16:00:00" ;;
  glm)        RES="-c 2 --mem=16G -t 0-06:00:00" ;;
  glm_design) RES="-c 1 --mem=8G -t 0-01:00:00" ;;
esac
cmd="sbatch -J $JOBNAME $RES --array=${list}%${MAXPAR} -o $LOGDIR/${JOBNAME}_%A_%a.out $HERE/slurm/compiled_task.sbatch $STAGE $MODEL"
echo "$cmd"
if (( DRY == 0 )); then
  out=$($cmd); echo "$out"
  echo "$(date -Is) $STAGE $MODEL subjects=$list $out" >> "$DERIV_DIR/submissions.log"
fi
