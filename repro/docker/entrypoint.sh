#!/bin/bash
# uep-repro <stage> [args...]   e.g.  uep-repro all_figures    uep-repro preprocess 1    uep-repro glm 45 1
# All paths come from env vars (BIDS_DIR, DERIV_DIR, FIG_DIR, ARTIFACT_DIR, NCPU); see README.md.
set -e
mkdir -p "${MCR_CACHE_ROOT:-/tmp/mcr_cache}"
if [[ $# -eq 0 ]]; then set -- info; fi
exec /opt/uep-repro/bin/run_uep_repro.sh "${MCR_ROOT:-/opt/matlabruntime/R2024b}" "$@"
