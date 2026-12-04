# Pooled-network manuscript analyses

Use `R/main.R` to build pooled ASDComm networks and run the analyses below.

## Scripts

| File | Purpose | Manuscript figure |
| --- | --- | --- |
| [`R/main.R`](../R/main.R) | Build one ASDComm network or run the manuscript analyses | |
| `R/network.R` | Build RGCCA expression profiles, estimate cell-type GRNs and combine the two score matrices | |
| [`network_score_distribution.R`](../R/analysis/network_score_distribution.R) | Summarize six networks and their communication score distributions | Fig. 2 |
| [`regional_network_comparison.R`](../R/analysis/regional_network_comparison.R) | Compare the ACC and PFC networks within each diagnostic group | Fig. 3 |
| [`differential_communication.R`](../R/analysis/differential_communication.R) | Compare ASD and control networks using the saved 100-permutation distributions | Fig. 4 |
| [`regulatory_cascades.R`](../R/analysis/regulatory_cascades.R) | Summarize regulatory cascades, SFARI annotations and hub degrees | Fig. 5 |
| [`method_comparison.R`](../R/analysis/method_comparison.R) | Compare top-50 overlap, localization of simulated target cell types and directional agreement with published mouse recordings | Fig. 6 |
| `R/plotting.R`, `scripts/compose_figures.py` | Render English panels and assemble the result figures | |

Run the analysis scripts through `R/main.R` or call them directly with `Rscript`.

## Requirements

The scripts were checked with R 4.5.1. Network inference requires `data.table`, `R.utils`, `tidyverse`, `dorothea`, `RGCCA` and `igraph`. Network inference was tested with `dorothea` 1.20.0, `RGCCA` 3.0.3 and `igraph` 2.1.4.

Result summaries also use `jsonlite`. Figure rendering requires Cairo support, Arial, and the R packages `ggplot2`, `ggraph`, `ggtext`, `patchwork`, `ragg`, `CellChat`, `circlize`, `ComplexHeatmap`, `gtable`, `rlang` and `dplyr`. The figures were tested with `ggplot2` 3.5.2. Figure assembly requires Python 3 with `pypdf` and `reportlab`, plus Poppler's `pdftoppm`. Use `--pdftoppm` to specify the executable if needed.

Run the commands below from the repository root.

## Build a network from expression data

Download `exprMatrix.tsv.gz` and `meta.tsv` from the [UCSC Cell Browser](https://cells.ucsc.edu/autism/downloads.html). UCSC provides this matrix as log2-transformed UMI counts. Match expression columns to nucleus IDs in the metadata and pool the retained nuclei by diagnosis, with separate inputs for ACC, PFC and the combined regions.

Set `ASD_EXPRESSION_ROOT` to a directory containing `meta.tsv` and the selected expression matrix (`ASD_ACC.tsv` or `ASD_ACC.tsv.gz` in this example). `meta.tsv` needs the columns `cell`, `cluster`, `diagnosis` and `region`. The expression matrix has genes in rows and nuclei in columns, with a gene identifier column named `gene` or `gene_ID`. The remaining column names must match `cell` in the metadata.

Set `ASD_LR_DB` to the merged ligand–receptor CSV, with ligand and receptor entries in the last two columns. The code uses human DoRothEA A–C interactions from the installed R package. See the [prior data notes](../data/priors) for sources.

```sh
export ASD_EXPRESSION_ROOT=./expression
export ASD_LR_DB=./merged_ligand_receptor.csv
Rscript --vanilla R/main.R build-network ASD_ACC
```

Valid data set names are `Control_all`, `ASD_all`, `Control_ACC`, `ASD_ACC`, `Control_PFC` and `ASD_PFC`. The output under `reproduced/reconstructed_networks/` contains the expression correlation, GRN similarity and communication matrices. A new build requires memory for several dense gene-by-gene matrices.

## Reproduce the tables and figures

Set `ASD_PROJECT_ROOT` to a local copy of the study's analysis archive. Keep the archive's directory structure and filenames.

- Results 1–3 read the six `.RData` networks and the saved comparison tables or permutation summaries.
- Result 4 reads the cascade results, SFARI annotations and hub tables. It matches the cascade inputs to the differential communication pairs from Result 3 or the archived table.
- Result 5 reads the saved top-50 sets, simulation readouts and experimental mapping tables.
- Figure rendering uses the saved plot objects and plotting inputs in the archive.

```sh
export ASD_PROJECT_ROOT=./analysis_archive
Rscript --vanilla R/main.R all --figures
Rscript --vanilla R/main.R differential_communication --figures
Rscript --vanilla R/analysis/differential_communication.R --figures
python scripts/compose_figures.py --input reproduced --output reproduced_figures
```

In PowerShell, use `$env:ASD_PROJECT_ROOT = './analysis_archive'`. Set `ASD_OUTPUT_DIR` to change the output directory. The five analyses write to `result1/` through `result5/`. Omit `--figures` to write tables only.

Files `Fig_1` through `Fig_5` correspond to manuscript Figs. 2 through 6. The manuscript workflow diagram and Illustrator layout edits are separate files. R's collation locale determines the circular node order in the six-network plot.
