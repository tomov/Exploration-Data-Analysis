---
name: reproduce-figures
description: Reproduce the figures and tables of Tomov et al. 2020 (Nat Commun, "Dissociable neural correlates of uncertainty underlie choices in exploration") with this repo. Use when asked to reproduce, regenerate, verify or check any figure, table or reported statistic of the UEP / exploration fMRI paper. Detects what is available (container, MATLAB, cached artifacts, BIDS data), picks the cheapest tier that can produce what was asked, runs it, and reports a figure -> status table checked against expected/expected.tsv.
---

# Reproduce figures (top-level skill)

## 0. Where am I?

The usual setup is the **OpenNeuro dataset**. In that case this repo is `<dataset>/code/uep-repro`, the container is in `<dataset>/code/containers/`, and tier B is in `<dataset>/derivatives/uep-repro/`. Check:

```bash
D=$(cd "$(dirname "$REPO")/.." && pwd)        # REPO = this repo; D = dataset root if the layout matches
grep -o '"DatasetType"[^,}]*' $D/dataset_description.json   # "raw" -> inside the dataset
ls $D/code/containers/ $D/derivatives/uep-repro/ 2>/dev/null
```

Inside the dataset, MATLAB runs from `<dataset>/code/uep-repro` with **no environment variables**:
- BIDS defaults to the dataset root;
- tier B is picked up automatically;
- outputs go to `~/uep-repro-out`, outside the dataset, which stays read-only.

Confirm the resolved paths with `repro('info')`. For the container, mount the dataset root at `/data/bids` (read-only) and an output directory at `/data/derivatives`. Copy tier B (`derivatives/uep-repro/{glmOutput,work}`) into that output directory first if you need it. See the README, section "How to reproduce".

## 1. Find out what is available

Run these checks from the repo root:

```bash
command -v docker podman apptainer singularity                   # container runtime?
ls $D/code/containers/uep-repro_*.{sif,tar} 2>/dev/null           # shipped image? (or docker.io/tomovm/uep-repro:29a135c)
command -v matlab && matlab -batch "ver('stats'), ver('images')" # own MATLAB with both toolboxes?
ls artifacts/behavior artifacts/neural 2>/dev/null               # tier-A cache (behavior/ always present)
ls ${BIDS_DIR:-$D}/sub-01/func 2>/dev/null | head               # raw BIDS?
ls $D/derivatives/uep-repro/glmOutput 2>/dev/null                # tier B?
echo $DERIV_DIR; ls $DERIV_DIR/glmOutput 2>/dev/null             # earlier outputs (glm/con)?
```

Pick a runner. Both runners use the same stage names.

- **Container:**
  - `docker load -i $D/code/containers/uep-repro_29a135c.tar`, then `docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $D:/data/bids:ro -v $OUT:/data/derivatives uep-repro:29a135c <stage> [args]`
  - `apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind $D:/data/bids:ro,$OUT:/data/derivatives $D/code/containers/uep-repro_29a135c.sif <stage> [args]`
  - The MATLAB Runtime licence flag is the **user's** decision. Ask before setting it on their behalf.
- **Own MATLAB:** run `./get_deps.sh` once, then `matlab -batch "addpath('$PWD'); repro('<stage>', args...)"`.

Arguments look different in the two runners. In MATLAB, numbers are passed as numbers: `repro('glm',45,1)`. In the container, they are plain words: `uep-repro glm 45 1`.

## 2. Choose a tier

| want | needs | do |
|---|---|---|
| Behavioral figures: fig1, fig2, tabS1, pxp, S1 to S6 | Nothing beyond the repo | Use the run-from-artifacts skill, or run `repro('figure','fig2')` directly |
| Neural figures: fig3, fig4, fig5, tab1, S7, S8, S9, tabS3 to tabS5, resid, glm2a | Group maps and ROI results, from `artifacts/neural/` (tier A) or `<dataset>/derivatives/uep-repro` (tier B) | Use the run-from-artifacts skill. With tier B you can also recompute the group maps from the first-level contrasts: `repro('con',45)` |
| Everything from raw data | BIDS data and a lot of CPU | Use the run-from-raw skill |

## 3. Run and verify

```matlab
repro('figure','list')   % table of figure names
repro('all_figures')     % or one figure at a time: repro('figure','fig3')
repro('check')           % writes $FIG_DIR/check_report.tsv
```

`check_report.tsv` has the columns figure, key, expected, got, tol, status and note. Status is PASS, KNOWN (a documented discrepancy), DIFF or MISSING. The release run gives 50 PASS, 4 KNOWN and 4 DIFF (the Table 1 TU-hat and DV-hat rows; README #3 and #13).

Outputs go to `$FIG_DIR` (default `$DERIV_DIR/figures`; inside the dataset that is `~/uep-repro-out/figures`):
- `<name>.png`, `<name>.pdf`, `<name>.json` and `<name>.log` for each figure;
- `all_figures_status.tsv` for the whole run.

A figure whose inputs are missing fails fast with `repro:missing`. Report it as "not run (inputs missing)", not as a code failure.

## 4. Report

Give the user a table with the columns: figure | status (PASS / DIFF / not run) | key numbers vs paper.

Explain the expected differences. README "Known discrepancies" lists them all; the main ones are:
- **Neural numbers** were re-preprocessed from defaced BIDS images. The tolerance is wide (t ± 0.6).
- **Fig 2:** the original code refits the condition GLME on the fly, so the intercept-vs-0 F tests move.
- **Simulations:** recomputed simulations carry Monte-Carlo noise.

If `repro('behavior','refit_fig3')` was run, quote `$FIG_DIR/refit_fig3.json`. It shows how close a refit gets to the canonical behavioral fit. The canonical fit is always the cached `artifacts/behavior/results_glme_fig3_nozscore.mat`.

Never edit `expected/expected.tsv` to make a check pass.
