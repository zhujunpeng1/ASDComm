# ASDComm
An R-based computational framework for calculating cell-cell communication strength matrices in ASD by integrating GRNs and snRNA-seq data.
## Overview
ASDComm overcomes the inherent limitations of relying solely on ligand-receptor expression analysis. By integrating cross-cell-type expression profile correlations with cell-type-specific GRN similarities, it provides a robust and biologically interpretable perspective for elucidating CCC dysregulation in ASD.
![Workflow of ASDComm](Workflow.png)
## Dependencies
This framework is built entirely in R. Please ensure you have installed the following core packages:
- **Inference:** `data.table`, `tidyverse`, `dorothea`, `RGCCA`, `readxl`, `pracma`, `igraph`, `WGCNA`
- **Visualisation:** `CellChat`, `limma`, `pheatmap`, `ggplot2`, `ggrepel`, `RColorBrewer`, `scales`, `patchwork`, `circlize`, `moments`, `ComplexHeatmap`, `tidygraph`, `ggraph`, `OmnipathR`

## Quick Start
```r
setwd("path/to/ASDComm")
source("_functions.R")

# Load prior knowledge
lr <- extract_ligand_receptor_genes("data/LR_database.csv")
tf <- extract_tf_target_interactions()

# Preprocess and align with metadata
expr    <- preprocess_expression_data("filtered_continuous_cells.tsv.gz", lr$genes, tf$genes)
meta    <- readxl::read_excel("meta_BA24_1823_Control.xlsx")
meta    <- meta %>% filter(cell %in% colnames(expr)) %>% arrange(match(cell, colnames(expr)))
sc_expr <- expr[, meta$cell, drop = FALSE]

# Cross-cell-type correlation and GRN inference
rgcca <- compute_rgcca_correlation(sc_expr, meta)
grn   <- infer_cluster_grn(rgcca$sc_expr, tf$interactions, meta)

# Fuse into communication matrix
cor  <- rgcca$cor_matrix
sim  <- Sim.network(as.data.frame(grn$significant_edges))
comm <- sqrt(cor * sim)
rownames(comm) <- colnames(comm) <- rgcca$cell_types

`Case_study.R` wraps the above into a batch loop over multiple samples.
```

## Downstream Analysis
ASDComm supports comprehensive downstream evaluations, including:
* Network Topology and Distribution Statistics
* Differential Cell Communication Analysis
* Construction of Multi-scale Pathogenic Cascades
* Spatial Specificity Assessment (ACC vs. PFC)
