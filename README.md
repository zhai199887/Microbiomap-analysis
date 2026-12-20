# Gut Virome Atlas

This repository accompanies *Integration of 135,002 samples reveals ecological links between the human gut virome and bacterial communities*. The study pairs bacterial and viral profiles for 135,002 human gut metagenomes. The [Gut Virome Atlas](https://microbiomap.online/) displays viral prevalence and mean relative abundance.

## Reproduce Figures 1–7

1. On Windows 11, install 64-bit R 4.5.2 and Python 3.13.9. Make sure the `python` command is available. The plots use Arial and Times New Roman.
2. [Download the code](https://github.com/zhai199887/Microbiomap-analysis/archive/refs/heads/main.zip) and extract it to a writable directory. A short path such as `C:\Microbiomap` works well.
3. Double-click **Run_Figures.cmd**. The launcher checks the R and Python packages, downloads the figure inputs from [release v1.0.0](https://github.com/zhai199887/Microbiomap-analysis/releases/tag/v1.0.0), checks their SHA-256 hashes and runs each figure in a fresh R session.

The first run downloads about 1.15 GB of data and expands it to 3.48 GB. Allow additional space for the package libraries, plots and temporary files. Later runs reuse verified local files. The main PDFs are written to `reproduced/fig1/Figure1.pdf` through `reproduced/fig7/Figure7.pdf`. The same directories contain the supplementary outputs and session information.

From RStudio, open `Run_Figures.R` and select **Source**. From a terminal in the repository root, run

```sh
Rscript --vanilla --encoding=UTF-8 Run_Figures.R
```

The launcher reuses installed packages that match [R-packages.txt](R-packages.txt) and [requirements.txt](requirements.txt). It installs missing R package versions in the project library `renv-library/` using pak and creates a Python environment in `.venv/` if needed. Install Rtools45 if an archived R package needs compilation. To select specific interpreters, set `RSCRIPT` and `MICROBIOMAP_PYTHON` to the corresponding executable paths.

## Inputs and outputs

The paths below are relative to the directory containing `Run_Figures.R`. For example, a checkout in `D:\Virus` reads matrices from `D:\Virus\tables\matrices` and Figure 1 objects from `D:\Virus\visualization\fig1\rds`.

| Figure | Analysis | Saved objects | Supplementary figures | Supplementary tables |
| --- | --- | --- | --- | --- |
| [1](visualization/fig1/Figure1.R) | Cohort, prevalence and diversity | `visualization/fig1/rds/` | S2–S3 | S2 |
| [2](visualization/fig2/Figure2.R) | Geography, diversity and ordination | `visualization/fig2/rds/` | S4–S15 | S3–S6 |
| [3](visualization/fig3/Figure3.R) | Regional differences and signatures | `visualization/fig3/rds/` | S16–S20 | S7–S13 |
| [4](visualization/fig4/Figure4.R) | Phylogeny and genomic traits | `visualization/fig4/rds/` | S21–S24 | S14–S21 |
| [5](visualization/fig5/Figure5.R) | Age groups and predicted bacterial hosts | `visualization/fig5/rds/` | S25–S28 | S22–S31 |
| [6](visualization/fig6/Figure6.R) | Taxonomic and functional composition | `visualization/fig6/rds/` | S29–S33 | S32–S39 |
| [7](visualization/fig7/Figure7.R) | Diversity, geography and host characteristics | `visualization/fig7/rds/` | S34 | S40 |

Figure S1 is the study flow diagram supplied in the reference outputs. Table S1 is the manuscript sample metadata table. The sample identifiers and study accessions are in `tables/matrices/samples.csv`. Use `sample_key` to join sample rows across files.

The filtered matrices contain 233 bacterial species and 7,033 viral operational taxonomic units (vOTUs). Bacterial relative abundance uses prokaryotic root coverage as the denominator. The filtered viral matrix uses all detected viral abundance in each specimen before filtering. Row sums can therefore be less than one. The rows in `votu_taxonomy_7033.csv` follow the vOTU columns in `viruses_filtered.csv`.

## Data files and provenance

The release contains the original input tables, saved R objects and reference outputs. To retrieve every archive, including the full bacterial matrix, cohort and Sandpiper inputs, and original figures and tables, run

```sh
python download_data.py --all
```

For offline use, copy the release archives and all numbered volumes (`.zip.001`, `.zip.002`, etc.) into `archives/` and run the same command. The downloader joins the volumes in order and checks the complete archive. The [manifest](release-files.json) lists each path, byte count and SHA-256 checksum. If a file differs, the downloader stops and reports its path. Keep local edits in a separate copy.

The figure scripts start with the supplied matrices and saved statistical results. Figure 3 reads the verified rank-specific estimates in Tables S9–S13. Figure 4 reads archived annotation results for panels G and H. The launcher stops if a required saved result is missing or incompatible. The [processing scripts](pipeline/) and [input notes](inputs/README.md) document the upstream work. Rebuilding the cohort and viral reference index from raw data requires additional source files, including the cohort eligibility module and original reference sketches.

The full and filtered bacterial and viral matrices are archived separately for release through [Zenodo](https://doi.org/10.5281/zenodo.25444128). The full viral matrix uses total sample hash weight as its denominator. The figure scripts use the filtered matrix included in this release.
