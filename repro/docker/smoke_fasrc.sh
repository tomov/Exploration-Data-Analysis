#!/bin/bash
#SBATCH -p fasse -c 2 --mem 24G -t 0-02:00:00 -J uep_csmoke
# Smoke test of the .sif from tier-A artifacts only (empty derivatives dir), WITHOUT accepting the
# MathWorks Runtime licence on the user's behalf: the image's runtime is replaced by the
# FASRC-licensed MATLAB R2024b install (MCR_ROOT).
D=${DERIV_DIR:?export DERIV_DIR=/path/to/output dir}
SIF=$(ls -t $D/container/uep-repro_*.sif | head -1); echo "SIF=$SIF"
rc_all=0
for st in "info" "figure pxp" "figure S5" "figure fig2text" "figure fig2" "figure S3" "figure fig3" "figure fig4" "figure fig5" "figure tab1" "figure S7" "figure S9" "figure resid" "figure glm2a" "figure S8" "check"; do
  echo "=== $(date) $st"
  apptainer exec --bind /n/sw/matlab-R2024b --bind $D/test_container:/data/derivatives --env MCR_ROOT=/n/sw/matlab-R2024b,MCR_CACHE_ROOT=/tmp/mcr_$SLURM_JOB_ID $SIF /usr/local/bin/uep-repro $st
  rc=$?; echo "=== exit $rc"; (( rc )) && rc_all=$rc
done
exit $rc_all
