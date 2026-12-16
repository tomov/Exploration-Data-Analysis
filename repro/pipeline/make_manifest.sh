#!/bin/bash
# Write <dir>/MANIFEST.tsv (file, bytes, sha256, produced_by, used_by) for artifacts/ (tier A) or a release dir (tier B).
# usage: pipeline/make_manifest.sh [DIR]   (default: <repo>/artifacts)
set -eo pipefail
REPO_DIR=$(cd "$(dirname "$0")/.." && pwd)
DIR=${1:-$REPO_DIR/artifacts}
meta() {  # produced_by <TAB> used_by, by file name
  case "$1" in
    */results_glme_fig3_nozscore.mat) printf 'authors (model_comparison.m @9b783af); canonical, see README\tevery GLM regressor (get_latents), fig2, tabS1, S1, S2, S3, S4, S5, tab1';;
    */results_glme_fig4_nozscore.mat) printf "repro('figure','fig2') (fitglme, R2024b)\tfig2, S2";;
    */results_glme_fig4_zscored_2018.mat) printf 'authors (results_glme_fig4.mat, 2018, z-scored V)\tfig2text';;
    */results_glme_learning_nozscore.mat) printf "repro('figure','S2') (fitglme on model choices, rng default)\tS2";;
    */results_glme_fig3_nozscore_TrustRegion2D_fixed.mat) printf "repro('figure','pxp') (model_comparison_fixed.m)\tpxp";;
    */simulate.mat) printf 'authors (simulate.m)\tS3';;
    */simulate_more*.mat) printf "authors / repro('behavior','simulate_more')\tS4";;
    */recovery_gen_mvnrnd.mat) printf 'authors (recovery_gen.m)\tS6';;
    */main_effect_*) printf "repro('neural','main_effect')\tfig3, fig4";;
    */univariate_decoder_*) printf "repro('neural','decoder',k)\ttab1";;
    */univariate_decoder_residuals2_*) printf "repro('neural','residuals')\tresid";;
    */cross_subj_*bic*) printf "repro('neural','bic')\tfig5";;
    */glm_bic_bms.mat) printf "repro('neural','glm2a_bms')\tglm2a";;
    */vifs.mat) printf "repro('neural','vifs')\tS8";;
    */spmT_0001.nii.gz|*/contrasts.mat) printf "repro('con',m)\tfig3, fig4, fig5, S7, S9, tabS3-5";;
    */con_*.nii*) printf "repro('glm',m,s)\trepro('con',m)";;
    *) printf '\t';;
  esac
}
{
  printf 'file\tbytes\tsha256\tproduced_by\tused_by\n'
  (cd "$DIR" && find . -type f ! -name MANIFEST.tsv | sed 's#^\./##' | sort) | while read -r f; do
    printf '%s\t%s\t%s\t%s\n' "$f" "$(stat -c %s "$DIR/$f")" "$(sha256sum "$DIR/$f" | cut -d' ' -f1)" "$(meta "/$f")"
  done
} > "$DIR/MANIFEST.tsv"
echo "wrote $DIR/MANIFEST.tsv ($(($(wc -l < "$DIR/MANIFEST.tsv") - 1)) files)"
