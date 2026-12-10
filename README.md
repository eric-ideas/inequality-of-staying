# The Inequality of Staying: Pay Compression and Sorting Without Technological Complementarity

ShangHung (Eric) Wu

- **Paper:** [`Paper_Final.pdf`](Paper_Final.pdf) (source: `Paper_Final.tex`)
- **Replication notebook:** [`replicate_paper_final.Rmd`](replicate_paper_final.Rmd). It reruns every script behind the paper, checks 72 numbers in the paper against the files they come from, and recompiles the paper. The report from the last verified run is in `output/replication/replicate_paper_final.html`.

## What is in this repository

| Path | Contents |
|---|---|
| `Paper_Final.tex`, `*.bib` | Paper source and bibliography |
| `replicate_paper_final.Rmd` | Replication notebook (stages 0–5, described inside) |
| `model.rmd`, `stylizedfact.rmd`, `portability_sorting.rmd`, `friction_model.R`, `m1.R`, `destination_sorting.R` | Stage 0: build the analysis files from the raw NLSY79 data |
| `paper_final_*.R` | Stage 1: empirical results (Tables 1–3 and 5, Appendix B) |
| `screening_model.py` | Stage 2: model calibration, counterfactuals, and the number macros the paper uses |
| `paper_figures.R` | Stage 3: figures |
| `output/paper_final/` | Results, figures and `model/numbers.tex` from the verified run. The paper compiles from these without rerunning anything. |
| `data/raw/nlsy79/source.json` | Download URL, size and SHA-256 of the NLSY79 release used |
| `renv.lock`, `requirements.txt` | R and Python package versions |

The raw NLSY79 data and the person-level analysis files built from it are not included. Download the data yourself as described below.

## Getting the data

The paper uses the NLSY79 public-use release for 1979–2022 (release updated 2025-01-21). The data are free from the U.S. Bureau of Labor Statistics. The full-cohort download is a single 450 MB zip that expands to about 14 GB.

```sh
mkdir -p data/raw/nlsy79/nlsy79_all_1979-2022
curl -L -o data/raw/nlsy79/nlsy79_all_1979-2022.zip \
  https://nlsinfo.org/cohort-data/nlsy79_all_1979-2022.zip
shasum -a 256 data/raw/nlsy79/nlsy79_all_1979-2022.zip
# expected: efb3bbd17ed602abf100be44802778ef88fad68aa80913cd07dce778ebda72d7
unzip data/raw/nlsy79/nlsy79_all_1979-2022.zip \
  nlsy79_all_1979-2022.csv nlsy79_all_1979-2022.cdb nlsy79_all_1979-2022.NLSY79 \
  -d data/raw/nlsy79/nlsy79_all_1979-2022
```

The scripts need the CSV and the codebook (`.cdb`). The `.NLSY79` file is the variable list, and it can be loaded into NLS Investigator. If the direct link has moved, the release is listed at <https://www.nlsinfo.org/content/access-data-investigator/accessing-data-cohorts>. If BLS has updated the release since then, the SHA-256 will differ and some numbers may change slightly.

## Running the replication

Requirements:
- **R 4.4.1:** restore the package versions with `Rscript -e 'renv::restore()'`.
- **Python 3.12:** with numpy and scipy, installed with `pip install -r requirements.txt`.
- **LaTeX:** a TeX Live installation with `latexmk`, `biber` and the `turabian-formatting` class.
- **Disk space:** about 20 GB free.

**From the raw data** (a fresh clone), from the repository root:

```sh
KMP_USE_SHM=0 OMP_NUM_THREADS=1 Rscript -e 'rmarkdown::render(
  "replicate_paper_final.Rmd", output_dir = "output/replication",
  params = list(rebuild_from_raw = TRUE, python = Sys.which("python3")))'
```

Stage 0 builds the analysis files in `data/derived/` and `output/` from the raw data, and takes several hours. The paper's own stages (1–5) then take about 25 minutes, mostly the two 399-draw worker bootstraps. The notebook sets `KMP_USE_SHM=0 OMP_NUM_THREADS=1` for each script itself. On macOS this avoids an OpenMP crash in the bootstraps.

**After the analysis files exist,** later runs can skip Stage 0 by leaving out `rebuild_from_raw = TRUE`. In that case Stage 0 only checks the files and records their hashes.

**Only the paper:** `latexmk -pdf Paper_Final.tex` compiles it from the committed results in `output/paper_final/`.

The notebook stops if any of the 72 checked numbers differs from its source. The manifest in `output/replication/manifest.json` records the hashes of the scripts and analysis files used.

## Status of the verification

On 2026-12-07, stages 1–5 were run from the analysis files built earlier from the raw data. All 27 output files in `output/paper_final/` matched the previous results exactly, the figures rendered identically, and all 72 checked numbers matched. The full path from the raw download (`rebuild_from_raw = TRUE`) has not been rerun from scratch since the notebook was written.
