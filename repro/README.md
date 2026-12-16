# Reproduction package: Tomov, Truong, Hundia & Gershman (2020)

*Dissociable neural correlates of uncertainty underlie choices in exploration.* Nat Commun 11:2371.
https://doi.org/10.1038/s41467-020-15766-z

This package regenerates every figure and analysis table of the paper from the raw BIDS dataset on
OpenNeuro (accession `ds00XXXX`, placeholder until release). It uses the **original** analysis code
(`code/`, the authors' repository at commit a424d28) and the original SPM12 / ccnl-fmri pipeline. The
code changes are minimal, and every one is listed in [PATCHES.md](PATCHES.md).

## Docker Hub image (this `docker` branch)

The container is published on Docker Hub. It is the same image as `code/containers/uep-repro_29a135c.*` in the OpenNeuro dataset.

| | |
|---|---|
| image | [`docker.io/tomovm/uep-repro`](https://hub.docker.com/r/tomovm/uep-repro) |
| tags | [`29a135c`](https://hub.docker.com/r/tomovm/uep-repro/tags?name=29a135c) (built from commit 29a135c), `latest` |
| digest | `sha256:3d17c440913d13bb81c4812fda89e66868953cdc5dda4700c0756ba993e60b16` |
| pin | `docker.io/tomovm/uep-repro@sha256:3d17c440913d13bb81c4812fda89e66868953cdc5dda4700c0756ba993e60b16` |

The image contains the MathWorks MATLAB Runtime, which has its own licence (see [Licensing](#licensing)). It starts only if **you** accept that licence with `AGREE_TO_MATLAB_RUNTIME_LICENSE=yes`.
```bash
docker pull docker.io/tomovm/uep-repro:29a135c                       # or pin: docker pull docker.io/tomovm/uep-repro@sha256:3d17c440913d13bb81c4812fda89e66868953cdc5dda4700c0756ba993e60b16
mkdir -p out
# figures from the cached artifacts baked into the image (minutes)
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/data/derivatives docker.io/tomovm/uep-repro:29a135c all_figures
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/data/derivatives docker.io/tomovm/uep-repro:29a135c check
# with the OpenNeuro dataset (raw BIDS at its root; optional tier B copied into out/ first)
cp -r /path/to/ds00XXXX/derivatives/uep-repro/glmOutput /path/to/ds00XXXX/derivatives/uep-repro/work out/   # optional
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -e NCPU=4 -v /path/to/ds00XXXX:/data/bids:ro -v $PWD/out:/data/derivatives \
    docker.io/tomovm/uep-repro:29a135c preprocess 1
# Apptainer / Singularity
apptainer pull uep-repro_29a135c.sif docker://docker.io/tomovm/uep-repro:29a135c
apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind /path/to/ds00XXXX:/data/bids:ro,$PWD/out:/data/derivatives \
    uep-repro_29a135c.sif all_figures
```
The available stages are listed below (Stages). Container arguments are plain words, for example `glm 45 1`. The primary, self-contained route is still the OpenNeuro dataset, described in the next section.

## How to reproduce

### Primary path: the OpenNeuro dataset (self-contained)
The OpenNeuro dataset (accession `ds00XXXX`, placeholder until release) contains everything you need:

| location in the dataset | what |
|---|---|
| `sub-*/`, `dataset_description.json`, ... | raw BIDS data (defaced T1w, BOLD, `events.tsv`) |
| `code/uep-repro/` | this repository (snapshot of the release commit, tier-A artifacts included) |
| `code/containers/uep-repro_29a135c.{tar,sif}` | the container (docker-archive and Apptainer image) plus `.sha256` |
| `derivatives/uep-repro/` | tier B: first-level contrasts, group maps and all result `.mat` files (BIDS derivative) |

1. Download the dataset, e.g. `aws s3 sync --no-sign-request s3://openneuro.org/ds00XXXX ds00XXXX`. You can also use `openneuro download` or DataLad. If you only want figures from the cached results, you can skip `sub-*/`.
2. Point your coding agent at the skills in `code/uep-repro/skills/`. For Claude Code, from the dataset root: `cp -r code/uep-repro/skills .claude/skills`. Or tell the agent to read `code/uep-repro/skills/reproduce-figures/SKILL.md`. The skills detect what is available (container, MATLAB, BIDS, tier B), pick the cheapest path, run it, and check every number against `expected/expected.tsv`.

The agent is optional. You can do the same by hand.

**Container** (no MATLAB licence needed; see [Licensing](#licensing) for the Runtime licence flag):
```bash
cd ds00XXXX
docker load -i code/containers/uep-repro_29a135c.tar          # or use the .sif below
mkdir -p out && cp -r derivatives/uep-repro/glmOutput derivatives/uep-repro/work out/   # optional: tier B, about 16 GB
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD:/data/bids:ro -v $PWD/out:/data/derivatives uep-repro:29a135c all_figures
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD:/data/bids:ro -v $PWD/out:/data/derivatives uep-repro:29a135c check
# Apptainer / Singularity (HPC):
apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind $PWD:/data/bids:ro,$PWD/out:/data/derivatives \
    code/containers/uep-repro_29a135c.sif all_figures
```
- **Mounts.** The dataset root is mounted read-only as the BIDS input (`/data/bids`). All outputs go to `out/` (`/data/derivatives`; figures in `out/figures`).
- **Without tier B in `out/`,** the image uses the tier-A cache baked into it. That covers every behavioral figure and the neural figures from cached group maps and ROI results.
- **With tier B copied in,** the full decoder/ROI result files are used instead of the trimmed tier-A copies. Recomputing group maps from the first-level contrasts (`con_group`) needs the MATLAB route; the 29a135c image predates that stage.
- **From raw data,** run `preprocess <s>`, `glm <m> <s>`, and so on (see Stages).

**Your own MATLAB** (R2024b tested; Statistics and Machine Learning Toolbox, Image Processing Toolbox):
```bash
cd ds00XXXX/code/uep-repro
./get_deps.sh                       # once: SPM12 r6906 (public tarball, sha256-checked) + ccnl-fmri atlases
matlab -batch "addpath(pwd); repro('info'); repro('all_figures'); repro('check')"
```
Run from `<dataset>/code/uep-repro`, the code needs **no environment variables**:
- `BIDS_DIR` defaults to the dataset root (two levels up), provided its `dataset_description.json` has `"DatasetType": "raw"`.
- Tier B is found at `<dataset>/derivatives/uep-repro` and seeded into the output directory as needed. First-level subject directories are symlinked; results and group maps are copied. Tier B itself is never modified.
- Outputs go **outside the dataset**, to `~/uep-repro-out` (`DERIV_DIR`; figures in `~/uep-repro-out/figures`). The dataset can therefore stay read-only.
- Override any of these with `BIDS_DIR`, `DERIV_DIR`, `FIG_DIR` and `UEP_TIERB_DIR`. `repro('info')` prints the resolved paths.

### Alternatives
- **(a) GitHub:** `git clone -b repro https://github.com/tomov/Exploration-Data-Analysis && cd Exploration-Data-Analysis/repro`. This is branch `repro` of the original analysis repository: the paper's analysis code at the top level, with this package in `repro/`. Then set `BIDS_DIR` to a downloaded copy of the dataset, and `UEP_TIERB_DIR` to its `derivatives/uep-repro` if you want tier B.
- **(b) Docker Hub:** `docker.io/tomovm/uep-repro:29a135c` (also `:latest`), digest `sha256:3d17c440913d13bb81c4812fda89e66868953cdc5dda4700c0756ba993e60b16`. This is the same image as `code/containers/`. The `repro-docker` branch of https://github.com/tomov/Exploration-Data-Analysis documents pulling and running it.
- **(c) Your own MATLAB, outside the dataset:** run `addpath('<repo>'); repro(...)` with `BIDS_DIR`/`DERIV_DIR` set. `setup_paths` is called by `repro` and adds only the repo and SPM.

### What each tier gives
| tier | you need | gives you | time |
|---|---|---|---|
| **A. artifacts only** | container **or** MATLAB R2024b + Statistics & Image Processing toolboxes | all behavioral figures (Fig 1, 2, S1 to S6, Supp Table 1, PXP), plus the neural figures from cached group maps and ROI results | minutes |
| **B. from first-level contrasts** | the above, plus `derivatives/uep-repro` (tier B) | group maps recomputed from the first-level contrasts (`repro('con_group',m)`), cluster tables, Fig 3 to 5, S7, S9, plus the full decoder/ROI result files | about 1 h |
| **C. from raw BIDS** | the above, plus the BIDS data (about 60 GB) and a cluster or a lot of patience | everything, from preprocessing up | about 3 h CPU per subject for preprocessing; about 1 h per subject per GLM; decoders about 4 h each |

### Stages (`repro(stage, args...)`; the compiled entry point uses the same names)

| stage | what | output |
|---|---|---|
| `datacsv` | rebuild `data.csv` (behavior) from BIDS `events.tsv` | `DERIV/work/data.csv` |
| `verify_bids` | check the BIDS route against the authors' CSV route: row-wise behavior and GLM onset structs for GLMs 29/36/45/67 to 72 | `DERIV/verify/verify_bids_report.txt` |
| `selftest` | about 10 minutes: segmentation, normalisation, batch system, GLME prediction | `DERIV/selftest` |
| `stage s` | unzip the T1w and good BOLD runs of subject `s` | `DERIV/subjects/sub-XX/preproc` |
| `preprocess s` | `ccnl_fmri_preproc` (realign+unwarp, coregister, segment, normalise to 2 mm MNI, 8 mm smoothing) | `swu*.nii`, `rp_*.txt`, `.preproc_done` |
| `glm m s` | first-level GLM `m` for subject `s` (`ccnl_fmri_glm`) | `DERIV/glmOutput/model<m>/subj<s>` |
| `glm_design m s` | design-only GLM (for VIFs, GLM 36) | |
| `con m` | group contrasts (`ccnl_fmri_con`) for the paper's contrast list | `DERIV/glmOutput/model<m>/con<k>/spmT_0001.nii` |
| `con_group m` | group one-sample t-tests only, from the first-level `con_*.nii` of tier B (no betas needed; own MATLAB only, not in container 29a135c) | same |
| `neural <analysis>` | `masks`, `main_effect`, `decoder k` (k = 1 to 6), `bic`, `residuals`, `glm2a_bms`, `vifs`, `all` | `DERIV/work/*.mat` |
| `behavior <analysis>` | `refit_fig3`, `fig4`, `simulate`, `simulate_more`, `recovery` (recomputations; they never overwrite the canonical cache) | `DERIV/work/recompute/` |
| `figure <name>` / `all_figures` | one figure or table | `FIG_DIR/<name>.{png,pdf,json,log}` |
| `check` | compare `FIG_DIR/*.json` with `expected/expected.tsv` | `FIG_DIR/check_report.tsv` |

On Slurm, `pipeline/run_pipeline.sh preprocess|glm <m>` submits resumable job arrays of the compiled
binary. Finished subjects are skipped. See `skills/run-from-raw/SKILL.md`.

## Figures

| name | paper panel | GLM (paper → code) | inputs | runtime |
|---|---|---|---|---|
| fig1 | Fig 1 task and predictions | – | analytic, `images/figure1Aleft.png` | s |
| fig2 | Fig 2 probit intercepts and slopes, F tests, w1 to w3 | – | `data.csv`, `results_glme_fig3_nozscore.mat` (cached) | 2 min |
| fig3 | Fig 3 \|RU\| map + RLPFC betas | GLM 1 → 45 | group spmT, `main_effect_*.mat` | min |
| fig4 | Fig 4 TU map + DLPFC betas | GLM 1 → 45 | same | min |
| fig5 | Fig 5 \|DV\| map + BIC correlations | GLM 2 → 29 | group spmT, `cross_subj_*_bic_*.mat` | min |
| tab1 | Table 1 augmented models | 45, 29 | decoder `.mat` files | s |
| tabS1 | Supp Table 1 model comparison | – | cached GLME | s |
| pxp | text: PXP = 1 | – | `data.csv` (fits per subject) | 1 min |
| S1 to S6 | Supp Figs 1 to 6 (learning, psychometric, simulations, performance, recovery) | – | `data.csv`, cached fits and simulations | min (S4: cached; recompute about 2 h) |
| S7 | Supp Fig 7 corrected \|RU\|/TU maps | 45 | group spmT | min |
| S8 | Supp Fig 8 VIFs | **36** | `vifs.mat` | min |
| S9 | Supp Fig 9 single-regressor GLMs | 67/68/69 | group spmT | min |
| tabS3/4/5 | Supp Tables 3 to 5 cluster tables | 45, 45, 29 | group spmT + atlases | min |
| resid | text: residual variance vs TU² | 29 | residuals `.mat` | s |
| glm2a | SI GLM 2A (RT control) BMS | 29/71/72 | first-level GLMs | min |

Paper GLM names map to code numbers as follows: GLM 1 = 45, GLM 2 = 29, GLM 2A = 71 (72 = RT only),
Supp Fig 9 = 67/68/69. GLM 36 is used only for the VIFs.

## Data flow and the canonical behavioral fit

Every fMRI regressor (RU, TU, V/TU, |DV|) is computed by `code/get_latents.m` from the Kalman filter.
The |DV| regressor also uses the subject-specific weights from the mixed-effects probit fit
`results_glme_fig3_nozscore.mat`. **The canonical default downstream is the cached fit shipped in
`artifacts/behavior/`**, the file the authors used. `repro('behavior','refit_fig3')` recomputes it
from `data.csv` and writes `FIG_DIR/refit_fig3.json`, which reports the cached-vs-refit differences in
fixed effects, random effects and BIC (see Known discrepancies, item 1).

`data.csv` is rebuilt from BIDS `events.tsv` (`pipeline/uep_make_datacsv.m`).
`repro('verify_bids')` confirms that the rebuilt file reproduces the authors' `data.csv`:
- discrete columns match exactly;
- onsets agree within 0.1 ms (BIDS rounding);
- the GLM onset/pmod structs are identical, with a maximum onset difference of about 5e-5 s.

## Known discrepancies (code vs paper, or package vs original run)

1. **Behavioral GLME refit.**
   - The cached `results_glme_fig3_nozscore.mat` was written by `model_comparison.m` as of commit 9b783af (default `EBMethod`). HEAD's version (commit 80787bb onward) adds `'EBMethod','TrustRegion2D'`.
   - `repro('behavior','refit_fig3')` refits the models in R2024b and writes two reports:
     - `refit_fig3.json`: the 9b783af code as is. The V-only and V+RU models reproduce the cache to 1e-10. The models with V/TU land in a worse optimum (BIC 11998 vs 8315, and 7941 vs 6656).
     - `refit_fig3_bestfit.json`: the maximum likelihood over the default, `fminunc` and random-start optimizers. This reproduces the **hybrid** (V+RU+V/TU; BIC 6655.89, |Δw| < 3e-6) and V/TU models exactly.
   - The hybrid is the fit that every GLM regressor uses, so the fMRI design is reproducible from raw data (`UEP_BEHAV_FIT=refit`).
   - The max-likelihood search also finds better optima for the cached softmax (V; BIC 8003 vs 8415) and UCB (V+RU; BIC 6943 vs 7982) fits. The authors' Supp Table 1 used local optima for those two models. The hybrid still wins: 6656 vs 6943.
   - The figures use the cached file, as in the paper.
2. **Fig 2 F statistics (text).**
   - The published Fig 2 *plot* is reproduced exactly by the code (`fig:behav`, non-z-scored V; compare `code/reference_pdfs/behav.pdf`).
   - The F tests quoted in the text come from an earlier fit with z-scored V: `results_glme_fig4.mat`, committed by the authors in 2018 and shipped as `artifacts/behavior/results_glme_fig4_zscored_2018.mat`.
   - `repro('figure','fig2text')` runs the same contrasts on that fit and reproduces the text exactly: 21.0, 10.8, 17.9, 4.1, 3.4, 0.06.
   - The code's own fit gives, for intercept RS vs SR, RR vs SS, RS vs 0 and SR vs 0: 21.4, 4.5, 15.9 and 13.7. These are marked KNOWN in `repro('check')`.
   - The slope tests and w1 to w3 are identical in both.
3. **Table 1, |DV| row.** The code uses ROI #1 of the GLM-29 cluster list (`DV_roi_idx = 1`, Cerebelum_6_L). The text says left M1. Fig 5b/c and the residual analysis use ROI #2 (Precentral_L). We follow the code. With the BIDS re-preprocessing, the uncorrected extent-100 GLM-29 list that `get_masks` builds has the same four clusters in the same order (Cerebelum_6_L, Precentral_L, Calcarine_L, Precuneus_L), so the ROI indices mean the same regions as in the original. In the cluster-FWE map (Fig 5A) the order differs; `fig5 peak_DV_*` is therefore the peak of the strongest FWE cluster: [-38 -8 62], t = -6.88, exactly the paper's peak.
4. **Parameter recovery (Supp Fig 6).** `recovery_gen.m` samples generating weights from N(0, I); the Methods say N(0, 10 I). We follow the code.
5. **Supp Fig 8 (VIFs)** comes from GLM 36, an earlier GLM with the same parametric modulators, not GLM 45 (code).
6. **Supplementary Tables 3 to 5.** The published labels were merged by hand from several atlases. We run the atlas used by the final code (HarvardOxford for RU, AAL2 for TU, AnatomyToolbox for DV) and write `FIG_DIR/tab_clusters_*.tsv`.
7. **Brain-map panels** were bspmview screenshots. They are now rendered by `figures_code/uep_render_map.m`: three orthogonal sections on the SPM avg152T1 template, with the paper's thresholds. The ROI outline is drawn at its MNI coordinate instead of hand-placed pixels.
8. **Re-preprocessed from BIDS.**
   - OpenNeuro images are defaced and were converted by dcm2niix. The original pipeline used the lab's DICOM→NIfTI conversion on the CBS cluster.
   - Group statistics therefore differ slightly from the paper; neural tolerances in `expected/` are wide (t ± 0.6).
   - Behavioral numbers do not depend on imaging and are matched tightly.
9. **Unseeded simulations** (`simulate.m`, `simulate_more.m`, `recovery_gen.m`, model panels of S1/S2). The cached outputs used by the paper are shipped. Recomputations differ by Monte-Carlo noise. `fig:psycho` is seeded (`rng default`, PATCH P-PSY2).
10. **Missing files in the authors' repo.**
    - `results_glme_learning.mat` is a misnamed file (P-PSY1).
    - The `*_TrustRegion2D.mat` fits used only for an unreported decoder statistic are absent (P-DEC1).
    - `wse.m` existed only as a subfunction of another file.
11. **sub-04** has 280 trials: run 8 has no behavior, and its BOLD (47 volumes) is excluded, as in the original.
12. **Excluded runs** are identical to the original `goodRuns`: s3 runs 1 and 3, s4 runs 5 and 8, s6 run 4, s13 run 4, s17 run 5, s18 run 5.
13. **Table 1, rows with the decoded TU (V/TU-hat), FAIL after re-preprocessing.** In our run these rows give BIC 6428 (RLPFC), 6427 (DLPFC) and 6424 (both), against 6421.6, 6358.5 and 6359.0 in the paper. The log-likelihood barely improves over the baseline (-3167.8 vs -3168.4), whereas the paper's DLPFC row gains about 30. All other Table 1 rows match: the baseline exactly, and the RU rows to within 0.5 BIC. The cause is in the regressor itself. `augment_table_with_decoded_regressor` uses `V ./ dec`, a division by the decoded TU activation. In the re-preprocessed data, about 60% of the decoded DLPFC TU values are <= 0 and about 11% lie within 0.1 SD of zero. As a result, more than 99% of the regressor's squared norm comes from 1% of the trials (diagnostic: `pipeline/diag_decoded_tu.m`). The decoded RU and DV regressors enter linearly and are unaffected. The analysis is fragile to the intensity scaling and baseline of the activations, and these differ between the original CBS conversion and the OpenNeuro dcm2niix images. The authors' activations are not public, so we cannot test this directly. The Fig 4 DLPFC TU main effect itself is reproduced (t(30) = 3.39 vs 3.36). Whether the authors' activations were mostly positive is not known.
14. **ROI voxels outside the analysis mask (PATCH P-NANVOX/P-RESMS).** 1–7 voxels of a 10-mm ROI (565 or 1114 voxels) fall outside the SPM mask in subjects 4, 8, 15 and 20. They are ignored in the ROI average, as the authors' residual code already does with `nanmean`. Without this patch, `main_effect` silently drops those subjects (t(27) instead of t(30)); with it, Fig 3/4 match the paper to within 0.06 in t.
15. **Compiled vs interactive MATLAB, sub-01** (`repro('compare_routes',...)`). Preprocessing is bit-identical (`rp_*`, `swu*`: max |diff| = 0). The GLM 45 onsets differ by at most 5e-5 s between the two routes. In run 8 this moves one microtime bin, so the betas there differ by up to 0.3%. Runs 1–7 agree to about 1e-5 (relative).
16. **Decoder 5** (RU and TU together) saves its result, then loads the outputs of decoders 1 and 4 for two extra LR-test printouts. Run it after them; see `pipeline/slurm/neural_array.sbatch`.

## Layout
```
repro.m  setup_paths.m  repro_config.m  get_deps.sh
code/            original analysis code (a424d28) + data.csv, data/*.csv, masks/mask.nii   (PROVENANCE.md)
external/        ccnl-fmri (2018), mfit, helper; spm12/ is fetched by get_deps.sh          (PROVENANCE.md)
pipeline/        BIDS adapter, stage wrappers, Slurm scripts, compiled build, launcher
figures_code/    scripted brain-map renderer and neural figure/table wrappers
artifacts/       tier-A cached intermediates (MANIFEST.tsv)
expected/        numbers from the paper (expected.tsv) for repro('check')
docker/          Dockerfile, build.sh, README.md
skills/          agent skills (reproduce-figures, run-from-raw, run-from-artifacts, troubleshooting).
                 They belong in .claude/skills/, but this build environment's permission system blocked
                 writes there, so the owner moves them: git mv skills .claude/skills
```

## Licensing
- **Data.** The OpenNeuro dataset's CC0 licence covers the **data**: raw BIDS and tier-B derivatives. It does **not** cover the third-party software shipped with the code or inside the container.
- **MATLAB Runtime.** The container image contains the MathWorks **MATLAB Runtime** (base image `containers.mathworks.com/matlab-runtime:r2024b`), which is governed by its own MathWorks Runtime licence.
  - The image will not start until you accept that licence by setting `AGREE_TO_MATLAB_RUNTIME_LICENSE=yes`. Use `-e` with Docker or `--env` with Apptainer.
  - The flag is deliberately not set in the image. Setting it is your decision; read the licence first.
- **SPM12** (r6906, in the compiled binary and fetched by `get_deps.sh`) is licensed under the **GNU GPL v2**. Its source is available from the FIL (https://www.fil.ion.ucl.ac.uk/spm/).
- **Original analysis code** © the authors.
- **ccnl-fmri and mfit** are lab code: their licence is to be confirmed by the owner (see `external/PROVENANCE.md`).


