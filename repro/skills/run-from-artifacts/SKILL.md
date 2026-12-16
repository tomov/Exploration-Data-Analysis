---
name: run-from-artifacts
description: Regenerate the UEP paper's figures and tables (Tomov et al. 2020) from the cached intermediates shipped in artifacts/ (behavioral fits, simulations, group t-maps, ROI/decoder/BIC results) without any fMRI data or preprocessing. Takes minutes. Use for a quick reproduction or when no BIDS data / no cluster is available.
---

# Run from cached artifacts (minutes, no fMRI data)

## What is cached

`artifacts/MANIFEST.tsv` lists each file with its size, sha256, the stage that produced it, and the figures that use it.

- `artifacts/behavior/`
  - `results_glme_fig3_nozscore.mat`: the canonical hybrid-model fit (the authors' own file)
  - simulation outputs: `simulate.mat`, `simulate_more*.mat`, `recovery_gen_mvnrnd.mat`
  - condition-probit fits
- `artifacts/neural/` (when present)
  - group maps: `glmOutput/model<m>/con<k>/spmT_0001.nii.gz`
  - ROI betas: `main_effect_*.mat`
  - decoder, BIC and residual summaries
  - `glm_bic_bms.mat` and `vifs.mat`

Tier B, at `<dataset>/derivatives/uep-repro` (or `UEP_TIERB_DIR`), holds the full versions of the result files plus first-level contrasts. It is used automatically when the repo sits at `<dataset>/code/uep-repro`.

The first time a figure is made, `repro` copies these files into `$DERIV_DIR/work`. Tier B takes precedence over tier A. It also unpacks the group maps into `$DERIV_DIR/glmOutput`. Files that already exist there are never overwritten.

## Commands

**Own MATLAB** (R2024b, with the Statistics and Image Processing toolboxes):

```bash
cd <dataset>/code/uep-repro
./get_deps.sh          # once; installs SPM12 r6906 + atlases, needed for maps/tables
matlab -batch "addpath(pwd); repro('info'); repro('all_figures'); repro('check')"   # outputs: ~/uep-repro-out
# outside the dataset layout, set DERIV_DIR (and UEP_TIERB_DIR if you have tier B) first
```

**Container:**

```bash
cd <dataset>
docker load -i code/containers/uep-repro_29a135c.tar      # or docker pull docker.io/tomovm/uep-repro:29a135c
mkdir -p out   # optional tier B: cp -r derivatives/uep-repro/glmOutput derivatives/uep-repro/work out/
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD:/data/bids:ro -v $PWD/out:/data/derivatives uep-repro:29a135c all_figures
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD:/data/bids:ro -v $PWD/out:/data/derivatives uep-repro:29a135c check
# Apptainer: apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind $PWD:/data/bids:ro,$PWD/out:/data/derivatives code/containers/uep-repro_29a135c.sif all_figures
```

**A single figure:** `repro('figure','fig2')`, or `uep-repro figure fig2` in the container.

**List all figures:** `repro('figure','list')`.

## Expected runtime

- fig1: seconds.
- fig2 and S2: about 2 minutes each, because the condition GLME is refit if no cached fit exists.
- pxp: about 1 minute.
- Each map or table: under 1 minute.

## Notes

- If `artifacts/neural/` is absent, the neural figures need group maps from a previous run in `$DERIV_DIR/glmOutput`. Without those, use the run-from-raw skill.
- Setting `UEP_USE_CACHE=0` ignores the cache and makes the figure code recompute what it can. The one exception is the canonical behavioral fit, which is always used.
- The MATLAB Runtime licence flag is the user's decision. Do not set it for them without asking.
