---
name: run-from-raw
description: Run the complete UEP (Tomov et al. 2020 Nat Commun) analysis from the raw OpenNeuro BIDS dataset - download, SPM12 preprocessing, first-level GLMs, group contrasts, ROI/decoding/BIC analyses, figures - locally or on Slurm, with resource estimates and resume behaviour. Use when asked to reproduce the paper from raw data or to rerun any imaging stage.
---

# Run from raw BIDS data

## 0. Get the data (about 60 GB)

The OpenNeuro accession is still a placeholder (`ds00XXXX`). Any one of these commands downloads the dataset:

```bash
openneuro-py download --dataset ds00XXXX --target-dir $BIDS_DIR
aws s3 sync --no-sign-request s3://openneuro.org/ds00XXXX $BIDS_DIR
datalad install https://github.com/OpenNeuroDatasets/ds00XXXX.git && datalad get -r ds00XXXX
```

What the dataset contains:
- 31 subjects, `sub-01` to `sub-31`, in `task-exploration`.
- 8 runs of 242 volumes per subject.
- `sub-04` `run-08` is partial: 47 volumes and no events. It is excluded, as in the original analysis.

## 1. Configure and check

If this repo is the copy inside the dataset (`<dataset>/code/uep-repro`), `BIDS_DIR` already defaults to the dataset root. The outputs default to `~/uep-repro-out`.

Preprocessed data takes about 10 GB per subject while running. Point `DERIV_DIR` at a large scratch area **outside the dataset**:

```bash
export DERIV_DIR=/path/to/large/scratch/uep NCPU=4    # BIDS_DIR too, if the repo is not inside the dataset
./get_deps.sh          # own MATLAB only; the container already includes SPM
```

For the container, mount the dataset root read-only at `/data/bids` and `$DERIV_DIR` at `/data/derivatives`. The image is `code/containers/uep-repro_29a135c.sif`, or `docker.io/tomovm/uep-repro:29a135c`.

Then run these checks:

```matlab
repro('info')
repro('verify_bids')   % BIDS behavior must reproduce the authors' data.csv; report goes to DERIV/verify
repro('selftest')      % about 10 min; checks SPM segmentation/normalisation and GLME prediction
```

## 2. Stages, in order

Every stage can resume. Finished units write a marker file, and a rerun skips any unit that has its marker.

| # | stage | unit | cost per unit | marker |
|---|---|---|---|---|
| 1 | `preprocess s` | subject 1 to 31 | about 2 to 3 h; 1 CPU; 8 GB RAM; about 25 GB temporary disk, about 6 GB kept | `subjects/sub-XX/preproc/.preproc_done` |
| 2 | `glm m s` for m in 45 29 67 68 69 71 72 | subject × GLM | about 0.5 to 1 h; 8 GB RAM | `glmOutput/model<m>/subj<s>/.glm_done` |
| 2b | `glm_design 36 s` | subject | minutes | `.design_done` |
| 3 | `con m` for the same GLMs | GLM; needs all 31 subjects | about 10 min | `glmOutput/model<m>/.con_done` |
| 4 | `neural masks` | once | minutes | none |
| 5 | `neural main_effect`, `neural decoder k` (k = 1 to 6, independent of each other), `neural bic`, `neural residuals`, `neural glm2a_bms`, `neural vifs` | analysis | decoders and residuals about 4 h each; the others take minutes | `.mat` files in `DERIV/work` |
| 6 | `all_figures`, then `check` | none | minutes | `FIG_DIR/*` |

Optional behavioral recomputations never overwrite the canonical cache:
- `behavior refit_fig3`: minutes
- `behavior simulate`
- `behavior simulate_more`: about 2 h
- `behavior recovery`

## 3. Parallelism

**Local.** Subjects are independent, because each one runs in its own subject directory. Run them in a loop:

```bash
for s in $(seq 1 31); do uep-repro preprocess $s; done
```

Or run several at once with `xargs -P`.

**Slurm, compiled binary (FASSE example).** `pipeline/run_pipeline.sh` submits job arrays of the compiled binary, which needs no MATLAB licence. It skips subjects that are already finished or still running.

```bash
pipeline/run_pipeline.sh preprocess --dry-run   # shows what would be submitted
MAXPAR=20 pipeline/run_pipeline.sh preprocess
pipeline/run_pipeline.sh glm 45                 # after preprocessing
```

Logs go to `$DERIV_DIR/logs/`. Each submission is recorded in `$DERIV_DIR/submissions.log`.

**Slurm, interactive MATLAB.**

```bash
sbatch pipeline/slurm/matlab_stages.sbatch "'con',45" "'neural','main_effect'"
```

The stages run in order. By default the job stops at the first failing stage; set `STOP_ON_ERROR=0` to keep going.

On a shared cluster, follow the site rules:
- Never run MATLAB on a login node.
- Poll the scheduler rarely; FASRC allows at most once every 10 minutes.

## 4. Resume after a failure

Rerun the same command. Finished units are skipped. For units that did not finish:
- A subject whose preprocessing died has no `.preproc_done`. Its partial directory is wiped and restaged automatically.
- A GLM directory without `.glm_done` is recomputed.
- Group contrasts refuse to start until all 31 subjects have `.glm_done`.

## 5. Disk

- After preprocessing, each subject keeps about 6 GB: the smoothed `swu*` runs and `wBrain`. Intermediate `u*` and `wu*` files are deleted unless `UEP_KEEP_INTERMEDIATE=1`.
- Each GLM takes about 1 to 2 GB per subject.
