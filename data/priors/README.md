# Prior data

## Simulation inputs

| File | Contents |
| --- | --- |
| [`simulation_ligand_receptor_pairs.csv`](simulation_ligand_receptor_pairs.csv) | The 64 ligand-receptor pairs supplied to the six comparison methods in the simulation, in the original order. The table lists gene symbols. |
| [`prior_supported_modules.csv`](prior_supported_modules.csv) | The ligand, receptor, TF and targets in each perturbation module, with the assigned cell types and receptor-to-TF path. |
| [`receptor_baseline_gene_universe.csv`](receptor_baseline_gene_universe.csv) | The 44 receptor genes used for the expression baseline in each region and replicate. |

The pair list comes from the study's selected interactions in [OmniPath](https://omnipathdb.org/). These files describe the simulation design. The manuscript scripts summarize the saved simulation readouts in the analysis archive.

## Sources for network and cascade analysis

- The pooled ASDComm networks use a merged human ligand-receptor table from [CellPhoneDB](https://github.com/ventolab/cellphonedb-data), [CellChatDB](https://github.com/jinworks/CellChat), [CellTalkDB](https://xomics.com.cn/celltalkdb/download.php), [Cellinker](https://www.rna-society.org/cellinker/) and [CellCall](https://github.com/ShellyCoder/cellcall). Set `ASD_LR_DB` to the merged CSV. The versions of the individual inputs used to build the archived table were not recorded.
- [DoRothEA](https://bioconductor.org/packages/dorothea/) supplies the human TF-target prior. The network code uses `dorothea_hs`, confidence levels A to C. The study used package version 1.20.0.
- The cascade analysis uses [OmniPath](https://omnipathdb.org/) for signaling interactions and [SFARI Gene](https://gene.sfari.org/) for the risk gene annotations.
- The comparison on the unperturbed data uses the Consensus ligand-receptor resource from [LIANA](https://github.com/saezlab/liana).

The linked providers distribute the original databases under their own terms.

For the input layout and commands, see the [run guide](../../docs/manuscript-analysis.md).
