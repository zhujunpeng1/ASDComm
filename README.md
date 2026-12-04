# ASDComm

ASDComm estimates cell-cell communication scores from single-nucleus RNA sequencing (snRNA-seq) data.
## Overview

ASDComm combines correlations between cell-type expression profiles with overlap between cell type-specific gene regulatory networks (GRNs).
![Workflow of ASDComm](Workflow.png)

## Data

For the ASD analysis, download `exprMatrix.tsv.gz` and `meta.tsv` from the [UCSC Cell Browser Autism dataset](https://cells.ucsc.edu/autism/downloads.html). The matrix contains log2-transformed UMI counts. Match expression columns to nucleus IDs in the metadata. For the six-group workflow, pool nuclei by diagnosis for ACC, PFC and the two regions combined.

See [prior data](data/priors) for the database sources and simulation inputs.

## Dependencies

The workflow was tested with R 4.5.1. Network inference uses `data.table`, `R.utils`, `tidyverse`, `dorothea`, `RGCCA` and `igraph`. The tested versions of `dorothea`, `RGCCA` and `igraph` were 1.20.0, 3.0.3 and 2.1.4.

Analysis summaries also use `jsonlite`. Figure panels require Cairo, Arial and the R packages `ggplot2`, `ggraph`, `ggtext`, `patchwork`, `ragg`, `CellChat`, `circlize`, `ComplexHeatmap`, `gtable`, `rlang` and `dplyr`. The panels were tested with `ggplot2` 3.5.2.

## Quick Start

Run the commands from the repository root.

### Build a network

Set `ASD_EXPRESSION_ROOT` to a folder with `meta.tsv` and the expression matrix for the group you want to build. The metadata must contain `cell`, `cluster`, `diagnosis` and `region`. The matrix has genes in rows, a `gene` or `gene_ID` column, and one expression column per nucleus matching `cell` in the metadata. Set `ASD_LR_DB` to a CSV with ligand and receptor entries in the last two columns.

```sh
export ASD_EXPRESSION_ROOT=./expression
export ASD_LR_DB=./merged_ligand_receptor.csv
Rscript --vanilla R/main.R build-network ASD_ACC
```

The example reads `ASD_ACC.tsv` or `ASD_ACC.tsv.gz`. The other input names are `ASD_PFC`, `ASD_all`, `Control_ACC`, `Control_PFC` and `Control_all`. Each run saves the expression correlation, GRN similarity and communication matrices.

### Run the analyses

Set `ASD_PROJECT_ROOT` to the saved analysis inputs. Keep their directory structure and filenames. The scripts use the network matrices, permutation summaries, cascade results, simulation and comparison tables, and saved plotting inputs.

```sh
export ASD_PROJECT_ROOT=./analysis_archive
Rscript --vanilla R/main.R all --figures
```

For one analysis, replace `all` with its script name without `.R`, such as `differential_communication`. Omit `--figures` for tables only. Outputs go to `reproduced/` by default. Set `ASD_OUTPUT_DIR` to choose another location.

## Analyses

| Script | Analysis |
| --- | --- |
| [`network_score_distribution.R`](R/analysis/network_score_distribution.R) | Network scores and their distributions across six groups |
| [`regional_network_comparison.R`](R/analysis/regional_network_comparison.R) | ACC and PFC network comparison |
| [`differential_communication.R`](R/analysis/differential_communication.R) | Communication differences between ASD and control groups |
| [`regulatory_cascades.R`](R/analysis/regulatory_cascades.R) | Regulatory cascades, SFARI annotations and hub genes |
| [`method_comparison.R`](R/analysis/method_comparison.R) | Method overlap, localization of simulated target cell types and comparison with mouse recordings |
