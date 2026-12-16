# Site configuration for FASSE (source me). Edit for your cluster.
export REPO_DIR=${REPO_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}
export BIDS_DIR=${BIDS_DIR:?export BIDS_DIR=/path/to/BIDS dataset}
export DERIV_DIR=${DERIV_DIR:?export DERIV_DIR=/path/to/output dir}
export SPM_DIR=$REPO_DIR/external/spm12
export MCR_ROOT=${MCR_ROOT:-/n/sw/matlab-R2024b}          # MATLAB (or MATLAB Runtime) root for the compiled binary
export UEP_BIN=${UEP_BIN:-$DERIV_DIR/bin/uep_repro/run_uep_repro.sh}
export LOGDIR=${LOGDIR:-$DERIV_DIR/logs}
mkdir -p "$LOGDIR"
