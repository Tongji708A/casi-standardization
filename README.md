# Curve-Anchored Standardization Index (CASI): Replication Archive

[![License: MIT](https://img.shields.io/badge/Code%20License-MIT-blue.svg)](LICENSE)
[![Docs: CC BY 4.0](https://img.shields.io/badge/Docs-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Replication code, sensitivity experiments, bibliography, and manuscript sources for the **Curve-Anchored Standardization Index (CASI)** quantitative morphometrics study.

---

## Repository Structure

- `paper_main.tex` / `paper_main.pdf` - Main manuscript source and compiled PDF
- `paper_supplementary.tex` / `paper_supplementary.pdf` - Supplementary material
- `refs.bib` - Complete BibTeX bibliography
- `code/` - CASI reference implementation (Python and R), Sue-ware morphometric pipeline (`code/exp_sue/casi_sue.py`), 3D vessel profile utilities, and public comparative OBJ samples
- `scripts/experiments/` - Batch evaluation drivers and summary table generators
- `experiments/cb1013_r814/` - Sensitivity and CAD profile-recovery benchmark inputs (`PROTOCOL.md`)

## External Public Dataset

The Sue-ware raw input archive (Tatsuda et al., Zenodo record **18262381**, `ceramicnet-supplement-v1.0.7.zip`, CC BY 4.0) is obtained directly from its upstream Zenodo record rather than mirrored in this Git repository.

## Quick Reproduction

1. Download `ceramicnet-supplement-v1.0.7.zip` from [Zenodo record 18262381](https://zenodo.org/records/18262381) and verify its checksum as documented in the manuscript Methods section.
2. Run the primary pipeline using Python 3.11+ (`numpy`, `scipy`):
   ```bash
   python code/exp_sue/casi_sue.py
   ```
3. For sensitivity and profile-recovery experiments, follow `experiments/cb1013_r814/PROTOCOL.md`.

## Licensing

- **Software & scripts**: MIT License (see [`LICENSE`](LICENSE))
- **Manuscript text & figures**: Creative Commons Attribution 4.0 International (`CC-BY-4.0`)
