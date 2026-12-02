# Criminals PCA

This project runs a base-R principal component analysis on a 7-variable
correlation matrix. The matrix values are entered directly in
`pca_criminals.R`; no external data file or additional R packages are needed.

## Before running

Check the correlation values in the `lower` vector in `pca_criminals.R` against
your question paper or source. Edit them if needed.

## Run from R or RStudio

Set the working directory to this project folder, then run:

```r
setwd("D:/apps/Criminals Pca")
source("pca_criminals.R")
```

In RStudio, you can instead open `pca_criminals.R`, choose **Session > Set
Working Directory > To Source File Location**, and run this in the Console:

```r
source("pca_criminals.R")
```

## Run from Windows PowerShell

Open PowerShell in the project folder and run:

```powershell
Rscript pca_criminals.R
```

If `Rscript` is not recognized, add your R installation's `bin` folder to `PATH`
or run `Rscript.exe` using its full path.

## Outputs

The script creates these files, replacing previous results when run again:

- `output/tables/eigenvalues.csv`
- `output/tables/eigenvectors.csv`
- `output/tables/loadings.csv`
- `output/tables/retention_rules.csv`
- `output/figures/scree.png`
- `output/figures/loadings_pc1_pc2.png`
- `output/figures/loadings_heatmap.png`

The random seed is set to `2026`, so the parallel-analysis reference values are
reproducible across runs with the same R version.
