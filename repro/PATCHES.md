# Changes to the original code

`code/` is the authors' `Exploration-Data-Analysis` repository at commit a424d28. `external/` holds the
lab's ccnl-fmri, mfit, and helper code. Both were imported unmodified in the first commit of this repo
(b252bde). The patches below are kept as small as possible. In `code/`, each patched line carries a
`[uep-repro PATCH <id>]` comment. To see the exact diffs, run `git diff b252bde -- code external`.

| id | file | change | why | effect on numbers |
|---|---|---|---|---|
| P1 | `code/exploration_expt.m` | Paths (`subject` dirs, `modeldir`, `rsadir`) come from `repro_config` / env vars instead of hard-coded Cannon paths. `datadir` is `subjects/sub-XX/preproc`, `functional` is `run%03d.nii`. The `goodRuns` logic is unchanged. | Portability. The data now come from BIDS. | none |
| P-REC | `code/show_figure.m` (29 lines) | `repro_record(key, value)` calls next to every statistic the case already prints. In `fig:behav`, `[beta,~,stats] = fixedEffects(results)` is added so betas/SEs can be recorded. | Machine-checkable numbers (`expected/expected.tsv`, `repro('check')`). | none (record only) |
| P-MAPS | `code/show_figure.m` (`fig:RU`, `fig:TU`) | The white circle at hand-tuned pixel positions is commented out. | The bspmview screenshots are replaced by `figures_code/uep_render_map.m`, which draws the ROI outline at its true MNI coordinate. | none |
| P-PSY1 | `code/show_figure.m` (`fig:psycho`) | Loads `results_glme_learning_nozscore.mat`, the file that the same case creates a few lines earlier. | The original asks for `results_glme_learning.mat`, which no code ever writes (bug). | none |
| P-PSY2 | `code/show_figure.m` (`fig:psycho`) | `rng default` before the unseeded `binornd`. | Determinism. A fresh MATLAB session already starts in this state. | Supp Fig 2B (model panel) is deterministic. It cannot be bit-identical to the paper, whose seed is unknown. |
| P-PRINTCODE | `code/printcode.m` | `if isdeployed; return; end` | Source files are not readable inside a compiled CTF. | none |
| P-DEC1 | `code/univariate_decoder_refactored.m` | If `results_glme_fig3_norm_TrustRegion2D.mat` / `..._nozscore_TrustRegion2D.mat` are missing, `w` is set to NaN. | These fits were never committed to the authors' repo. They only feed `r_ax`/`p_ax`, which are not reported in the paper. The original crashed after hours of decoding, before saving. | none for the paper's numbers |
| P-RMPATH | `code/univariate_decoder_refactored.m`, `code/univariate_decoder_residuals2.m`, `code/cross_subj_lik_bic.m` | The `rmpath('/n/sw/helmod/.../spm/12.7487-fasrc01/external/fieldtrip/external/stats/')` call is guarded by `~isdeployed && exist(dir)`. | That path exists only on Cannon. On FASSE and in the container, FieldTrip is not on the path: `setup_paths` never adds it, and the compiled SPM copy excludes it. | none |
| P-NANVOX | `code/univariate_decoder_refactored.m`, `code/univariate_decoder_both_badre.m`, `code/main_effect.m` | The ROI average across voxels uses `mean(..., 2, 'omitnan')`. The number of NaN voxels is printed per subject. | In the BIDS re-preprocessing, a few ROI voxels fall outside some subjects' SPM analysis mask, so their betas and decoded values are NaN. The original `mean` then makes the whole trial NaN, which fails the `assert(all(~isnan(act(~exclude))))`. The authors' own `univariate_decoder_residuals2.m` already uses `nanmean` for the same average. | none when no voxel is NaN (the authors' data). Otherwise, the ROI average uses only in-mask voxels. |
| P-RESMS | `external/ccnl-fmri/ccnl_get_residuals.m` | The sanity check is now `max relative |ResSS/trRV - ResMS| < 1e-5`, which ignores NaN voxels. It was `immse(...) < 1e-9`. | `immse` is NaN as soon as one ROI voxel lies outside the mask, and it is an absolute test on a float32 image. | none (check only) |
| P-ANOVA | `code/show_figure.m` (`fig:simulate`) | When deployed, `anova1(perf, [], 'off')` and `multcompare(..., 'Display', 'off')`. | `statdisptable`, which draws anova1's table window, is non-deployable, so mcc excludes it. | none (display only) |
| new | `code/wse.m` | Copied verbatim from the subfunction in `plot_figures.m` (line 322). | `show_figure.m` calls `wse`, which only existed as a subfunction of another file. | none |
| moved | `code/{tcdf,cvpartition,cvpartitionImpl,cvpartitionInMemoryImpl}.m` → `attic_legacy_shadowing/` | Not on the path. | These are old copies of Statistics Toolbox functions. They shadow the R2024b toolbox and break `ttest`/`crossval` and `mcc` dependency analysis. | none (the toolbox versions are what the analysis means) |
| removed | `external/ccnl-fmri/spm_run_fmri_spec.m` | Deleted, so SPM's own file is used. | It was SPM's file plus `save shit.mat; disp(...)` debug lines. | none |
| SPM | `external/spm12/spm_est_non_sphericity.m` | `get_deps.sh` overlays SPM's official update $Id 6913 (taken from tag r7219, where the file is identical). | The r6906 tarball's version crashes with an explicit mask (undefined `M`). The lab's SPM copy had this update. | none (same code as the lab) |

## Additions that do not modify original files

- `pipeline/model_comparison_9b783af.m` is `model_comparison.m` exactly as it was at commit 9b783af, the commit that wrote the cached `results_glme_fig3_nozscore.mat` (default `EBMethod`). Only the output file name differs. It is used by `repro('behavior','refit_fig3')` to show that the cache can be regenerated. HEAD's `model_comparison.m` adds `'EBMethod','TrustRegion2D'`, which does **not** reproduce the cache; see the README, Known discrepancies.
- `pipeline/uep_make_datacsv.m` rebuilds `data.csv` from BIDS `events.tsv`. `pipeline/uep_verify_bids.m` checks that the result equals the authors' `data.csv` and that the GLM onset structs match.
- `figures_code/*` contains scripted replacements for the bspmview screenshot panels, plus thin wrappers that call the original `show_figure` cases.
