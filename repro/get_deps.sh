#!/usr/bin/env bash
# Fetch third-party dependencies that are NOT vendored in this repo.
#   SPM12 r6906 (public GitHub tag) + the one official SPM12 update file the
#   original analysis used (spm_est_non_sphericity.m $Id 6913, identical to the
#   copy in tag r7219). Without that update, r6906 crashes in spm_spm when an
#   explicit mask is given (undefined variable M) -- ccnl_fmri_glm always gives one.
#
# Usage: ./get_deps.sh [SPM_TARGET_DIR]   (default: external/spm12)
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
TARGET="${1:-$HERE/external/spm12}"
SPM_URL=https://github.com/spm/spm12/archive/refs/tags/r6906.tar.gz
SPM_SHA=780461fd7f233c1b910318de94fe6cb6277e274ada81e3fd943b27d5083ef89f
FIX_URL=https://raw.githubusercontent.com/spm/spm12/r7219/spm_est_non_sphericity.m
FIX_SHA=0567c9f8ee550d67f475f5789a77fd18ac16adebb991589fdd5aa374be274d80

if [[ -f "$TARGET/.uep_repro_ok" ]]; then echo "SPM already installed at $TARGET"; exit 0; fi
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
echo "Downloading SPM12 r6906 ..."
curl -fsSL -o "$TMP/spm.tgz" "$SPM_URL"
echo "$SPM_SHA  $TMP/spm.tgz" | sha256sum -c -
curl -fsSL -o "$TMP/spm_est_non_sphericity.m" "$FIX_URL"
echo "$FIX_SHA  $TMP/spm_est_non_sphericity.m" | sha256sum -c -
mkdir -p "$TMP/x"; tar xzf "$TMP/spm.tgz" -C "$TMP/x"
rm -rf "$TARGET"; mkdir -p "$(dirname "$TARGET")"
mv "$TMP/x/spm12-r6906" "$TARGET"
cp "$TMP/spm_est_non_sphericity.m" "$TARGET/spm_est_non_sphericity.m"
# atlases for ccnl_results_table are shipped gzipped
for f in "$HERE"/external/ccnl-fmri/atlases/*.nii.gz; do
  [[ -f "${f%.gz}" ]] || gunzip -kf "$f"
done
date > "$TARGET/.uep_repro_ok"
echo "SPM12 r6906 (+update 6913 of spm_est_non_sphericity.m) installed at $TARGET"
