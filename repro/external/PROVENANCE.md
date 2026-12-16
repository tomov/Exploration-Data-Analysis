# external/ provenance and licenses

| dir | what | source | version | license |
|---|---|---|---|---|
| `ccnl-fmri/` | Harvard CCN lab fMRI wrappers around SPM12 (preproc, GLM, contrasts, decoding, BIC, residuals, cluster tables) | `/n/gershman_ncf_l3/Lab/scripts/ccnl-fmri-2018` (== github.com/sjgershm/ccnl-fmri @ 06297a8, 2019-05-15, + one-line `EXPT.bases` option in `ccnl_fmri_glm.m`) | 2018/2019 copy used for the paper | no LICENSE file in the lab copy — owner to confirm before release |
| `ccnl-fmri/atlases/` | AAL2, AnatomyToolbox, HarvardOxford, Brodmann, RL, Talairach label maps (gzipped; `get_deps.sh` unzips) | same | — | per-atlas licenses (AAL2: GPL; HO: FSL license; Anatomy toolbox: research use) |
| `mfit/` | `bms.m` (random-effects Bayesian model selection, protected exceedance probability) | `/n/gershman_ncf_l3/Lab/scripts/mfit` (github.com/sjgershm/mfit) | lab copy | no LICENSE file in the lab copy — owner to confirm |
| `helper/` | `mni2cor.m`, `cor2mni.m` (used by `ccnl_bic`) | `/n/gershman_ncf_l3/Lab/scripts/helper` | lab copy | public domain / lab code |
| `misc/` | small helpers written for this package | this repo | — | same as this repo |
| `spm12/` | **not committed** — SPM12 r6906 from https://github.com/spm/spm12/archive/refs/tags/r6906.tar.gz (sha256 780461fd…) plus the official update `spm_est_non_sphericity.m` $Id 6913 (fetched from tag r7219, identical file) — exactly what the lab copy `/n/gershman_ncf_l3/Lab/scripts/spm12` contained. Installed by `../get_deps.sh`. | Wellcome Centre | r6906 (+6913 fix) | GPL-2 |

Removed from the vendored ccnl-fmri: `spm_run_fmri_spec.m` (a copy of SPM's file with `save shit.mat; disp(q); disp(i)`
debug lines added — numerically identical; dropping it makes SPM's own version be used).
