---
name: troubleshooting
description: Known pitfalls when running the UEP reproduction (Tomov et al. 2020) - SPM12 r6906 mask crash, Statistics-toolbox shadowing, personal startup.m, compiled-runtime cache, missing inputs, behavioral refit differences. Use when a repro stage fails or numbers look off.
---

# Troubleshooting

## `Undefined function or variable 'M'` in `spm_est_non_sphericity`
- Cause: the copy of this file in the stock SPM r6906 tarball.
- Fix: run `./get_deps.sh`. It overlays SPM's official 6913 update.
- Check: `external/spm12/.uep_repro_ok` exists.

## Strange behavior from `ttest`, `tcdf`, `binopdf` or `cvpartition`
- Cause: another copy of the function shadows the Statistics Toolbox one. Common sources are FieldTrip (when your own SPM has `external/fieldtrip` on the path) and old copies of toolbox files.
- Check: `which -all tcdf`.
- Fix: `setup_paths` never adds FieldTrip. Do not run the `spm fmri` GUI path setup before `repro`.

## A personal `startup.m` adds dead paths
- Fix: start MATLAB with `restoredefaultpath; addpath(REPO); repro(...)`, as `pipeline/slurm/matlab_stages.sbatch` does.
- The compiled binary ignores `startup.m`.

## Compiled binary is slow to start, or runs collide in the cache
- Fix: give each job a private `MCR_CACHE_ROOT`, e.g. `/tmp/mcr_$USER_$JOBID`.
- Never overwrite a binary that running jobs are using. Build into a new directory instead.

## `repro:missing`
- Cause: the figure's inputs have not been produced yet.
- Fix: the message names the stage to run first.

## `get_latents` assertion about GLME predictions
- Cause: `data.csv` must contain all 31 subjects, in the authors' order.
- Check: `repro('verify_bids')`.
- If the BIDS dataset is incomplete, `UEP_BEHAV_SOURCE=auto` uses the repo's `data.csv` rows for the missing subjects and prints a warning.

## The behavioral model refit does not match the cache
- With HEAD's `model_comparison.m` this is expected, because it uses `EBMethod` TrustRegion2D.
- Fix: run `repro('behavior','refit_fig3')` instead. It uses the commit-9b783af version, which is the one that wrote the cache.
- See README "Known discrepancies".

## Fig 2 intercept F tests differ from the paper
- Cause: the original code refits the condition GLME on the fly.
- See README "Known discrepancies".

## Preprocessing writes `mean.nii` into the current directory
- Cause: `ccnl_fmri_preproc` writes `mean.nii` into the working directory. `repro('preprocess',s)` avoids clashes by changing into the subject's own directory first.
- If you call the raw ccnl functions yourself, never run two subjects from the same working directory.
