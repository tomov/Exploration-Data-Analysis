#!/bin/bash
# Build the UEP reproduction container (run on a COMPUTE node, never a login node):
#   sbatch docker/build.sh                       # compile + podman build + save tar + apptainer sif
#   UEP_BIN_DIR=/path/to/compiled sbatch docker/build.sh   # reuse an existing mcc output
# Outputs in $OUT_DIR (default $DERIV_DIR/container): uep-repro_<commit>.tar (docker-archive), uep-repro_<commit>.sif
# Nothing is pushed anywhere; to publish:  podman load -i <tar>; podman push ...
#SBATCH -p fasse
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 0-04:00:00
#SBATCH -J uep_docker
set -eo pipefail
REPO_DIR=${REPO_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
[[ -f "$REPO_DIR/repro.m" ]] || REPO_DIR=${REPO_DIR:?export REPO_DIR=/path/to/uep-repro}   # sbatch copies the script
source "$REPO_DIR/pipeline/slurm/env_fasse.sh"
COMMIT=$(git -C "$REPO_DIR" rev-parse --short HEAD)
OUT_DIR=${OUT_DIR:-$DERIV_DIR/container}
CTX=$OUT_DIR/context_$COMMIT
TAG=${TAG:-uep-repro:$COMMIT}
mkdir -p "$OUT_DIR"; rm -rf "$CTX"; mkdir -p "$CTX/repo" "$CTX/docker"
# 1) compiled binary (MATLAB license needed only here)
if [[ -z "$UEP_BIN_DIR" ]]; then
  UEP_BIN_DIR=$OUT_DIR/bin_$COMMIT
  bash "$REPO_DIR/pipeline/build_compiled.sh" "$UEP_BIN_DIR"
fi
cp -r "$UEP_BIN_DIR" "$CTX/bin"
# 2) repo snapshot of the committed tree (+ unzipped atlases are inside the binary; data files read at runtime)
git -C "$REPO_DIR" archive HEAD | tar -x -C "$CTX/repo"
cp "$REPO_DIR/docker/Dockerfile" "$REPO_DIR/docker/entrypoint.sh" "$CTX/docker/"
# 3) build, check runtime location, smoke test
cd "$CTX"
BASE=""
for b in ${BASE_IMAGE:-containers.mathworks.com/matlab-runtime:r2024b docker.io/mathworks/matlab-runtime:r2024b}; do
  if podman pull "$b"; then BASE=$b; break; fi
done
[[ -n "$BASE" ]] || { echo "could not pull a MATLAB Runtime base image"; exit 1; }
echo "base image: $BASE ($(podman image inspect --format '{{.Digest}}' "$BASE"))"
podman build --build-arg BASE="$BASE" -f docker/Dockerfile -t "$TAG" .
podman run --rm --entrypoint ls "$TAG" /opt/matlabruntime
# The MathWorks runtime image refuses to start unless AGREE_TO_MATLAB_RUNTIME_LICENSE=yes is set at run
# time. Accepting that licence is the user's decision, so it is NOT baked into the image and the
# smoke tests only run if whoever launches this build has set it in the environment.
if [[ "${AGREE_TO_MATLAB_RUNTIME_LICENSE:-}" == yes ]]; then
  podman run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes "$TAG" info
else
  echo "NOTE: AGREE_TO_MATLAB_RUNTIME_LICENSE not set -> skipping container smoke tests"
fi
# 4) docker-archive tar + apptainer sif
TAR=$OUT_DIR/uep-repro_$COMMIT.tar; SIF=$OUT_DIR/uep-repro_$COMMIT.sif
rm -f "$TAR" "$SIF"
podman save --format docker-archive -o "$TAR" "$TAG"
apptainer build "$SIF" "docker-archive://$TAR"
if [[ "${AGREE_TO_MATLAB_RUNTIME_LICENSE:-}" == yes ]]; then apptainer exec "$SIF" /usr/local/bin/uep-repro info; fi
ls -la "$TAR" "$SIF"
sha256sum "$TAR" "$SIF" | tee "$OUT_DIR/uep-repro_$COMMIT.sha256"
