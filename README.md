# Gut Virome Atlas

## Input data

The full and filtered bacterial and viral abundance matrices are available in the [Zenodo dataset](https://zenodo.org/records/25444128). Each figure uses the saved R objects in its own `rds/` folder, from `visualization/fig1/rds/` through `visualization/fig7/rds/`.

## Reproduce Figures 1–7

[Download the repository](https://github.com/zhai199887/Microbiomap-analysis/archive/refs/heads/main.zip), extract it, and double-click **Run_Figures.cmd** on Windows. The launcher retrieves the required files, verifies their checksums and writes the figures and tables to `reproduced/fig1/` through `reproduced/fig7/`.

The tested environment uses R 4.5.2, Python 3.13.9, Arial and Times New Roman. With R and Python installed, you can also run the following command from the project directory.

```sh
Rscript --vanilla --encoding=UTF-8 Run_Figures.R
```

[Explore the atlas](https://microbiomap.online/)
