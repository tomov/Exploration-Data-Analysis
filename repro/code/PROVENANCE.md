# code/ provenance

Original analysis code of Tomov, Truong, Hundia & Gershman (2020) Nat Commun 11:2371,
from the authors' repository `Exploration-Data-Analysis` at commit **a424d28** ("output, jobs,").

Copied: every top-level `*.m`, `processing.py`, `README.md`, `data.csv`, the 62 PsychoPy CSVs in
`data/`, `masks/mask.nii`, `images/figure1Aleft.png` (Fig 1a), and the authors' rendered figure
PDFs (`reference_pdfs/`, regression targets). Large cached `.mat` results live in `artifacts/`.
Not copied: job logs (`output.tar.gz`), first-submission artifacts, screenshots of brain maps
(replaced by the scripted renderer in `figures_code/`).

All modifications are listed in `../PATCHES.md`; every patched line carries a `[uep-repro PATCH ...]`
comment. `git log -p -- code/` shows the exact diffs against the pristine import commit.
