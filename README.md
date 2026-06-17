# ASDComm
An R-based computational framework for calculating cell-cell communication strength matrices in ASD by integrating GRNs and snRNA-seq data.
## Overview
ASDComm overcomes the inherent limitations of relying solely on ligand-receptor expression analysis. By integrating cross-cell-type expression profile correlations with cell-type-specific GRN similarities, it provides a robust and biologically interpretable perspective for elucidating CCC dysregulation in ASD.
![Workflow of ASDComm](Workflow.png)
## Dependencies
This framework is built entirely in R. Please ensure you have installed the following core packages:
* RGCCA
* igraph
* dplyr
* dorothea (for high-confidence TF-Target interactions)

## Quick Start
*(核心推断代码)*

## Downstream Analysis
ASDComm supports comprehensive downstream evaluations, including:
* Network Topology and Distribution Statistics
* Differential Cell Communication Analysis
* Construction of Multi-scale Pathogenic Cascades
* Spatial Specificity Assessment (ACC vs. PFC)
