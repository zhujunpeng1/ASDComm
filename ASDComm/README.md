# ASDComm

Mapping dysregulated cell-cell communication in autism spectrum disorder.

An R-based computational framework for calculating cell-cell communication strength matrices in ASD by integrating GRNs and snRNA-seq data.

## Overview

Most cell-cell communication tools rely on ligand-receptor co-expression alone. ASDComm goes beyond this by integrating cross-cell-type expression correlations with cell-type-specific GRN similarities, providing a functionally grounded perspective on communication dysregulation in ASD. GRNs are inferred from snRNA-seq data via LIONESS perturbation and constrained by TF-target priors from DoRothEA. Communication scores are produced by fusing RGCCA-derived correlation matrices with GRN-based similarity matrices through geometric mean.

## Repository structure

`
ASDComm/
  _functions.R             Core inference functions (sourced by Case_study.R)
  Case_study.R             Inference pipeline (entry point)
  network_topology.R       Network topology maps + density histograms
  cohort_differential.R    limma differential analysis, heatmaps, lollipop
  multilayer_network.R     Sugiyama-layered regulatory network
  chord_diagram.R          Chord diagrams, bar plots, Excel supplement
  benchmarking.R           LIANA inference + UpSet + bubble chart
  data/
    Control/               Per-sample data (see below)
    ASD/
    LR_*.csv               Merged L-R database
  output/                  Generated figures and matrices
`

## Files

| File | What it does |
|------|-------------|
| _functions.R | Seven functions: extract_ligand_receptor_genes, extract_tf_target_interactions, preprocess_expression_data, compute_rgcca_correlation, compute_gene_adjacency, infer_cluster_grn, Sim.network. Pure definitions, sourced by Case_study.R. |
| Case_study.R | Loops over configured samples, calls _functions.R to preprocess data, run RGCCA, infer GRNs, fuse matrices, and save *_cor_*, *_sim_*, *_communication_* per sample. |
| 
etwork_topology.R | Circle plots of Control vs ASD communication networks; density histograms with skewness annotation. Self-contained. |
| cohort_differential.R | limma across 5 Control + 5 ASD samples. Heatmap with significance masks, lollipop chart of top differential edges, cohort-level bar plots, cell-type-specific metrics. Self-contained. |
| multilayer_network.R | Four-tier hierarchy (Ligands → Receptors → TFs → Targets) via OmnipathR + DoRothEA, laid out with Sugiyama algorithm, coloured by SFARI risk category. Self-contained. |
| chord_diagram.R | Fixed-threshold chord diagrams for ACC (BA24) and PFC; side-by-side bar plots; Excel Tables S1-S3. Self-contained. |
| enchmarking.R | Runs LIANA (6 methods), then benchmarks ASDComm via UpSet intersection matrix and gold-standard bubble chart. Self-contained. |

## Dependencies

**Inference:** data.table, 	idyverse, dorothea, RGCCA, eadxl, pracma, igraph, WGCNA

**LIANA:** liana, SingleCellExperiment, Seurat, openxlsx

**Visualisation:** CellChat, limma, pheatmap, ggplot2, ggrepel, RColorBrewer, scales, patchwork, circlize, moments, ComplexHeatmap, 	idygraph, ggraph, OmnipathR

## Quick start

`
setwd("path/to/ASDComm")

# Inference (run first — produces matrices under output/)
source("Case_study.R")

# Downstream (any order, after Case_study.R)
source("network_topology.R")
source("cohort_differential.R")
source("multilayer_network.R")
source("chord_diagram.R")
source("benchmarking.R")
`

## Data layout

Each sample goes under data/{COHORT}/filtered_cells_{ID}_BA24/ with two files:

- iltered_continuous_cells.tsv.gz — log2-transformed expression matrix (genes × cells, tab-separated).
- meta_BA24_{ID}_{COHORT}.xlsx — cell metadata with columns cell (barcode) and cluster (cell-type label).

Place the merged L-R database at data/LR_CellPhoneDB+CellChatDB+CellTalkDB+Cellinker+CellCall.csv.

> BA24 refers to the anterior cingulate cortex (ACC). Folder and file names use BA24; figure labels use ACC.

## License

MIT
