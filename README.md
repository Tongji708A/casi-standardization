# CASI standardization materials — R260814

Supporting materials for the CASI (Curve-Anchored Standardization Index) standardization working paper: main + supplementary TeX/PDF, bibliography, analysis code/scripts, and experiment inputs used in the review package.

**Working-paper id:** R260814 (`R260814-casi-standardization` on the authors' NAS CodeBase).

## License

- Text / PDF: **CC-BY-4.0** (proposed; confirm at submit).
- Code: **MIT** unless a file states otherwise.

## Contents

- `paper_main.tex` / `paper_main.pdf` — manuscript
- `paper_supplementary.tex` / `paper_supplementary.pdf` — supplement
- `refs.bib` — bibliography
- `code/` — CASI prototype (Python/R), Sue-ware analysis script, alt 3D pottery utilities and public Native-American OBJ samples used for alt-data checks
- `scripts/experiments/` — experiment helpers and 2026-10-18 ledger wave
- `experiments/cb1013_r814/` — CodeBuddy 2026-10-13 sensitivity/CAD recovery package inputs

## Not included (on purpose)

- The Sue-ware **input** archive (Tatsuda et al. Zenodo record **18262381**, `ceramicnet-supplement-v1.0.7.zip`, CC BY 4.0) is **not redistributed** here; obtain it from the original Zenodo record.
- No credentials, private keys, or provider-restricted raw expert annotations.
- Original review zip from 2026-10-10 was absent from the source tree at deposit time and is not fabricated.

## How to reproduce (high level)

1. Obtain the Sue-ware zip from Zenodo 18262381; verify md5 against the design note in the working paper.
2. Use `code/exp_sue/casi_sue.py` (Python 3.11+, NumPy, SciPy) for the main pipeline; see manuscript Methods and `experiments/cb1013_r814/PROTOCOL.md` for sensitivity/CAD recovery.
3. Seeds / worker counts are documented in the manuscript and job metadata where retained.

## Citation / release

Public archive intended under GitHub org **Tongji708A**, repository **casi-standardization**, release tag **v1.0** (Hao decision 2026-10-21; Zenodo deposit path dropped).

Creators: Hao Xu (corresponding; affiliation at submit).

Keywords: archaeology, morphometrics, CASI, standardization, reproducibility.
