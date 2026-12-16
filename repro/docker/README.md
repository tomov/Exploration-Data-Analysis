# Container

## Published image
- **Docker Hub:** [`docker.io/tomovm/uep-repro`](https://hub.docker.com/r/tomovm/uep-repro), tags `29a135c` and `latest`.
- **Digest:** `sha256:3d17c440913d13bb81c4812fda89e66868953cdc5dda4700c0756ba993e60b16`.
- **Same image in the OpenNeuro dataset:** `code/containers/uep-repro_29a135c.tar` (docker-archive, sha256 `0b0beb4b4786794db957b3d756debe50a1090fe31c3d5f8237797ec315adbf2b`) and `.sif` (sha256 `18cf6def597dca23157aaba269192aaf8a749ecb57c09523b9898c8729c0e985`).

```bash
docker pull docker.io/tomovm/uep-repro@sha256:3d17c440913d13bb81c4812fda89e66868953cdc5dda4700c0756ba993e60b16
docker run --rm -e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes -v $PWD/out:/data/derivatives docker.io/tomovm/uep-repro:29a135c all_figures
apptainer pull uep-repro_29a135c.sif docker://docker.io/tomovm/uep-repro:29a135c
apptainer run --env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes --bind $PWD/out:/data/derivatives uep-repro_29a135c.sif check
```

The image is the compiled `repro.m` (MATLAB Compiler R2024b) on top of the free MathWorks runtime image
`containers.mathworks.com/matlab-runtime:r2024b` (MathWorks registry; the SPEC's `containers/matlab-runtime` is not a Docker Hub repo). No MATLAB licence is needed to run it.

## Build (FASSE: on a compute node only)
```bash
sbatch docker/build.sh            # mcc compile -> podman build -> podman save (docker-archive) -> apptainer .sif
```
The outputs go to `$DERIV_DIR/container/`:
- `uep-repro_<commit>.tar`, loadable with `docker load` or `podman load`;
- `uep-repro_<commit>.sif`;
- `.sha256` checksums.

To reuse an existing compiled binary, set `UEP_BIN_DIR=<mcc output dir>`. The build script never pushes the image.

## Run
The MathWorks base image requires you to accept the MATLAB Runtime licence explicitly, by passing
`-e AGREE_TO_MATLAB_RUNTIME_LICENSE=yes` (Apptainer: `--env AGREE_TO_MATLAB_RUNTIME_LICENSE=yes`).
It is deliberately not set inside the image. Add it to each command below after reading the licence.
```bash
docker run --rm -v $PWD/out:/data/derivatives uep-repro:<commit> all_figures
docker run --rm -v $PWD/out:/data/derivatives uep-repro:<commit> check
docker run --rm -e NCPU=4 -v /bids:/data/bids:ro -v $PWD/out:/data/derivatives uep-repro:<commit> preprocess 1
apptainer exec --bind /bids:/data/bids,$PWD/out:/data/derivatives uep-repro_<commit>.sif uep-repro glm 45 1
```

### Environment variables

| variable | default | meaning |
|---|---|---|
| `BIDS_DIR` | `/data/bids` | input BIDS dataset |
| `DERIV_DIR` | `/data/derivatives` | all outputs |
| `FIG_DIR` | `$DERIV_DIR/figures` | figure output directory |
| `NCPU` | 1 | number of CPUs to use |
| `ARTIFACT_DIR` | `/opt/uep-repro/artifacts` | cached intermediates |
| `UEP_USE_CACHE` | 1 | `0` = recompute everything instead of using cached intermediates |

### What is in the image
- `/opt/uep-repro`: a snapshot of the committed repo, including the data files that the code reads at runtime (`code/data.csv`, `code/masks`, `artifacts/`, `expected/`).
- `/opt/uep-repro/bin`: the compiled binary. It bundles a pruned SPM12 r6906 (with the 6913 update, without FieldTrip or toolboxes) and the ccnl-fmri atlases.
