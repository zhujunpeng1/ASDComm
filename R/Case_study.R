################################################################################
## ASDComm case study: CS-GRN inference across Control and ASD cohorts
##
## Pipeline:
##   1. Load prior knowledge (L-R genes, TF-target pairs).
##   2. For each sample: preprocess, RGCCA correlation, LIONESS GRN, fuse.
##   3. Save per-sample matrices.
##
## Usage: setwd() to project root, then source() this script.
##
## Expected data layout:
##   data/{COHORT}/filtered_cells_{ID}_BA24/
##     filtered_continuous_cells.tsv.gz
##     meta_BA24_{ID}_{COHORT}.xlsx
##   data/LR_CellPhoneDB+CellChatDB+CellTalkDB+Cellinker+CellCall.csv
################################################################################

# ---- packages ----
suppressPackageStartupMessages({
  library(data.table)
  library(R.utils)
  library(tidyverse)
  library(dorothea)
  library(RGCCA)
  library(readxl)
  library(pracma)
  library(igraph)
  library(WGCNA)
})

source("functions.R")

# ---- config ----
PROJ_ROOT <- getwd()
REGION    <- "BA24"  # ACC

LR_DB_FILE <- file.path(PROJ_ROOT, "data",
                        "LR_CellPhoneDB+CellChatDB+CellTalkDB+Cellinker+CellCall.csv")
OUT_DIR <- file.path(PROJ_ROOT, "output")
if (!dir.exists(OUT_DIR)) dir.create(OUT_DIR, recursive = TRUE)

CONTROL_IDS <- c("1823", "5163", "5893", "5958", "6032")
ASD_IDS     <- c("4899", "5278", "5294", "5531", "6033")

# ---- prior knowledge ----
cat("\nLoading prior knowledge ...\n")

lr <- extract_ligand_receptor_genes(LR_DB_FILE)
tf <- extract_tf_target_interactions()

cat(sprintf("  L-R genes: %d\n", length(lr$genes)))
cat(sprintf("  TF-target genes: %d\n", length(tf$genes)))

# ---- per-sample loop ----
SAMPLES <- rbind(
  data.frame(COHORT = "Control", ID = CONTROL_IDS, stringsAsFactors = FALSE),
  data.frame(COHORT = "ASD",     ID = ASD_IDS,     stringsAsFactors = FALSE)
)

for (s in seq_len(nrow(SAMPLES))) {

  COHORT <- SAMPLES$COHORT[s]
  SAMPLE <- SAMPLES$ID[s]
  WORKDIR <- file.path(PROJ_ROOT, "data", COHORT,
                       sprintf("filtered_cells_%s_%s", SAMPLE, REGION))

  cat(sprintf("\nSample %d/%d: %s_%s\n", s, nrow(SAMPLES), COHORT, SAMPLE))

  if (!dir.exists(WORKDIR)) {
    warning(sprintf("Directory not found, skipping: %s", WORKDIR))
    next
  }
  setwd(WORKDIR)

  EXPR_FILE   <- "filtered_continuous_cells.tsv.gz"
  META_FILE   <- sprintf("meta_%s_%s_%s.xlsx", REGION, SAMPLE, COHORT)
  OUTPUT_FILE <- file.path(OUT_DIR, sprintf("%s_%s_Output_Matrices.RData", COHORT, SAMPLE))

  # 1. preprocess
  final_expr <- preprocess_expression_data(EXPR_FILE, lr$genes, tf$genes)

  # 2. align metadata
  meta_data <- read_excel(META_FILE, sheet = 1)
  meta_data <- meta_data %>%
    filter(cell %in% colnames(final_expr)) %>%
    arrange(match(cell, colnames(final_expr)))
  sc_expr <- final_expr[, meta_data$cell, drop = FALSE]

  # 3. RGCCA
  rgcca_res <- compute_rgcca_correlation(sc_expr, lr$genes, tf$genes, meta_data)
  cor_matrix <- rgcca_res$cor_matrix
  cell_types <- rgcca_res$cell_types
  sc_expr    <- rgcca_res$sc_expr

  # 4. LIONESS GRN
  grn_res <- infer_cluster_grn(sc_expr, tf$interactions, meta_data)

  if (length(cell_types) != length(unique(grn_res$significant_edges$V3))) {
    stop("Cluster count mismatch: matrix alignment failed.")
  }

  # 5. fuse
  sim_matrix <- Sim.network(as.data.frame(grn_res$significant_edges), directed = FALSE)
  cn <- grn_res$cluster_map$cluster_name
  rownames(sim_matrix) <- colnames(sim_matrix) <- cn

  communication_matrix <- sqrt(cor_matrix * sim_matrix)
  rownames(communication_matrix) <- colnames(communication_matrix) <- cn

  # 6. save
  dyn_cor  <- paste0(COHORT, "_cor_", SAMPLE)
  dyn_sim  <- paste0(COHORT, "_sim_", SAMPLE)
  dyn_comm <- paste0(COHORT, "_communication_", SAMPLE)

  assign(dyn_cor,  cor_matrix)
  assign(dyn_sim,  sim_matrix)
  assign(dyn_comm, communication_matrix)

  save(list = c(dyn_cor, dyn_sim, dyn_comm), file = OUTPUT_FILE)
  cat(sprintf("  Saved: %s\n", OUTPUT_FILE))
}

cat(sprintf("\nDone. Matrices saved to: %s\n", OUT_DIR))
