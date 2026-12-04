# ASDComm

ASDComm estimates cell-cell communication scores from single-nucleus RNA sequencing (snRNA-seq) data.
## Overview

ASDComm combines expression profile correlations with overlap between cell type-specific gene regulatory networks (GRNs). The manuscript uses these scores to compare cortical communication in autism spectrum disorder (ASD) and control groups.
![Workflow of ASDComm](Workflow.png)
## Dependencies

Network inference uses R with `data.table`, `R.utils`, `tidyverse`, `dorothea`, `RGCCA`, `igraph`. See the [run guide](docs/manuscript-analysis.md#requirements) for plotting and figure assembly dependencies.

## Pooled-network workflow

The six-group analysis uses [R/main.R](R/main.R) and the [manuscript analysis scripts](R/analysis). See the [run guide](docs/manuscript-analysis.md) for inputs and commands.

## Data

Download `exprMatrix.tsv.gz` and `meta.tsv` from the [UCSC Cell Browser Autism dataset](https://cells.ucsc.edu/autism/downloads.html). Prepare the pooled input matrices and match the nuclei to their metadata as described in the [run guide](docs/manuscript-analysis.md#build-a-network-from-expression-data).

The [simulation inputs](data/priors) list the ligand-receptor pairs, perturbation modules and receptors used in the method comparison.

## Quick Start

Run from the repository root. Set `ASD_EXPRESSION_ROOT` and `ASD_LR_DB` to build a network from expression data.

```sh
Rscript --vanilla R/main.R build-network ASD_ACC
```

Set `ASD_PROJECT_ROOT` to the saved analysis inputs to generate the manuscript tables and figures.

```sh
Rscript --vanilla R/main.R all --figures
```

## Downstream Analysis

- Six communication networks and score distributions
- Regional network comparison (ACC and PFC)
- Differential cell-cell communication
- Regulatory cascade analysis
- Comparison with six other methods
