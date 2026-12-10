# Replication package: The Inequality of Staying

**Paper:** *The Inequality of Staying: Pay Compression and Sorting Without Technological Complementarity*, ShangHung (Eric) Wu ([`Paper_Final.pdf`](Paper_Final.pdf))

## Overview

One R script, [`replicate.R`](replicate.R), reproduces every number, table and figure in the paper from the raw NLSY79 public-use data:
- It downloads the data if needed and builds the analysis samples.
- It estimates the empirical results and the alternative models.
- It runs the calibrated model in [`screening_model.py`](screening_model.py) and draws the figures.
- It checks each number typed into the paper against the results, then compiles `Paper_Final.tex`.

The results from the last full run are committed in `output/paper_final/`, so the paper compiles without rerunning anything (`latexmk -pdf Paper_Final.tex`).

## Data availability

The paper uses the **National Longitudinal Survey of Youth 1979 (NLSY79)**, public-use release covering 1979–2022 (release updated 2025-01-21). The U.S. Bureau of Labor Statistics distributes it free of charge, without registration or a data-use agreement. It may not be used to identify respondents.

- **Source:** U.S. Bureau of Labor Statistics, *National Longitudinal Survey of Youth 1979 cohort, 1979–2022 (rounds 1–30)*. Produced and distributed by the Center for Human Resource Research (CHRR), The Ohio State University, Columbus, OH. <https://www.nlsinfo.org/content/access-data-investigator/accessing-data-cohorts>
- **File used:** the full-cohort download, `https://nlsinfo.org/cohort-data/nlsy79_all_1979-2022.zip` (450,128,335 bytes, SHA-256 `efb3bbd17ed602abf100be44802778ef88fad68aa80913cd07dce778ebda72d7`). The scripts read its CSV and codebook (`.cdb`).

`replicate.R` downloads and unzips the file into `data/raw/nlsy79/` on its first run and stops if the checksum differs. BLS occasionally re-releases the data with corrections. A later release has a different checksum, and some numbers may then change slightly. To use a copy you already have, place `nlsy79_all_1979-2022.csv` and `nlsy79_all_1979-2022.cdb` in `data/raw/nlsy79/nlsy79_all_1979-2022/`.

The CPI-U annual averages used to deflate wages (BLS series CUUR0000SA0, January 2024 historical table) are typed into `replicate.R`. No other data are used. Neither the raw data nor the person-level files built from them are included in this repository.

## Computational requirements

- **R 4.4.1.** The packages used are data.table, fixest, deSolve, jsonlite, digest, ggplot2 and cowplot, at the versions in `renv.lock`. Restore them with `Rscript -e 'renv::restore()'`.
- **Python 3.12.** Needs numpy 2.2.6 and scipy 1.16.1 (`pip install -r requirements.txt`).
- **LaTeX:** TeX Live 2024 with `latexmk`, `biber` and the `turabian-formatting` class.
- **Font:** the figures use the STIX Two Text font.
- **Hardware:** last run on a MacBook Air (Apple M2, 8 cores, 16 GB RAM, macOS 26). It needs about 8 GB of memory and 10 GB of free disk space for the unzipped data.
- **Runtime:** 13 minutes on that machine, plus the download (450 MB).

## Instructions

From the repository root:

```sh
Rscript -e 'renv::restore()'          # once
pip install -r requirements.txt       # once
PYTHON=python3 Rscript replicate.R    # PYTHON: a Python with numpy and scipy
```

The script stops with an error if any step fails, if any of the 64 numbers typed into the paper differs from its source, or if the paper does not compile cleanly. `output/paper_final/checks.csv` lists each of those numbers next to its source. Seeds are fixed in the script, so a rerun reproduces the results exactly.

## Programs

| File | Contents |
|---|---|
| `replicate.R` | Steps 0–7 below |
| `screening_model.py` | Calibration, counterfactuals and sensitivity of the screening model (Sections 4–5, Appendix B); writes `output/paper_final/model/`, including the macros in `numbers.tex` that the paper uses |
| `Paper_Final.tex`, `*.bib` | The paper |

Steps of `replicate.R`:

0. Download the data; read the codebook.
1. Build the analysis samples (written to `data/derived/`, not committed):
   - **1a:** weekly employment spells, 1994–2018
   - **1b:** worker panel, AFQT and early earnings capacity
   - **1c:** 1988–2000 wage histories and persistent earnings capacity
   - **1d:** the 1994–2000 flow sample
   - **1e:** the worker bootstrap, 399 draws re-estimating earnings capacity
2. Empirical results.
3. Alternative models: endogenous search with additive or complementary production, and unequal offer access.
4. Screening model (`screening_model.py`).
5. Figures.
6. Checks.
7. Compile the paper.

## Tables, figures and in-text numbers

| Paper | Step | Output in `output/paper_final/` |
|---|---|---|
| Table 1 | 2a | `table1.csv` |
| Table 2, panels A and B; wage premium at large workplaces | 2b | `sorting_gaps.csv`, `ee_gap.csv` |
| Table 2, panel C; Figure 1(b); footnote on exit rates | 2c | `transitions.csv` |
| Figure 1(a) | 2f | `quintile_profile.csv` |
| Workplace-size cutoffs of 50, 200 and 500 employees (Section 2) | 2e | `thresholds.csv` |
| Table 3, data moments | 2b, 2d | `flows.csv`, `sorting_gaps.csv`, `median_split.csv` |
| Table 3, parameters and model fit; Table 4 | 4 | `model/numbers.tex`, `model/results.json`, `model/validation.json` |
| Table 4, data | 2d | `median_split.csv` |
| Figure 2 and the counterfactuals of Section 5 | 4, 5 | `model/fig_wedge.csv`, `model/numbers.tex` |
| Appendix B: Figure B1, Table B1 | 4, 5 | `model/fig_eps.csv`, `model/numbers.tex` |
| Appendix B: continuous earnings capacity | 2e | `separation_continuous.csv` |
| Appendix B: Figure B2; calibration footnote on alternative models | 3, 5 | `alternative_models.csv` |
| Figures 1, 2, B1, B2 | 5 | `figures/*.pdf` |

Every model number in the text and tables enters through a macro in `model/numbers.tex`. The other numbers typed into the paper are checked in Step 6 (`checks.csv`).

## References

U.S. Bureau of Labor Statistics. 2025. *National Longitudinal Survey of Youth 1979 cohort, 1979–2022 (rounds 1–30)*. Produced and distributed by the Center for Human Resource Research (CHRR), The Ohio State University. Columbus, OH.

U.S. Bureau of Labor Statistics. 2024. *Consumer Price Index for All Urban Consumers (CPI-U), U.S. city average, all items, historical table*, January 2024.
