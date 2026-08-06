################################################################################
## Multi-layered regulatory network with SFARI risk annotation
##
## Pipeline:
##   1. Aggregate L-R expression per cell-type pair → limma differential analysis.
##   2. LIONESS perturbation → limma for TF-target rewiring (P<0.05, |logFC|>0.15).
##   3. OmnipathR receptor→TF shortest paths (≤ 4 steps).
##   4. SFARI database mapping, ≥2 high-risk genes filter, regulatory mode annotation.
##   5. Landscape bar chart + Sugiyama-layered network.
##
## Requires:
##   - Case_study.R has been run (per-sample matrices in output/).
##   - SFARI-Gene_genes_export.csv under data/ (from https://gene.sfari.org).
################################################################################

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)
  library(readxl)
  library(limma)
  library(dorothea)
  library(OmnipathR)
  library(igraph)
  library(tidygraph)
  library(ggraph)
})

PROJ_ROOT <- getwd()
out_dir   <- file.path(PROJ_ROOT, "output")
data_dir  <- file.path(PROJ_ROOT, "data")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- configuration ----

target_pairs <- list(
  c("L5/6-CC", "Neu-NRGN-II"), c("AST-PP", "Neu-NRGN-I"),
  c("L5/6-CC", "OPC"),           c("AST-PP", "L5/6-CC"),
  c("L5/6",    "L5/6-CC"),       c("AST-FB", "L5/6-CC"),
  c("L5/6-CC", "Oligodendrocytes"), c("L5/6-CC", "Neu-mat"))
unique_cells <- unique(unlist(target_pairs))

ctrl_ids <- c("1823", "5163", "5893", "5958", "6032")
asd_ids  <- c("4899", "5278", "5294", "5531", "6033")
sample_info <- data.frame(
  Group      = c(rep("Control", 5), rep("ASD", 5)),
  ID         = c(ctrl_ids, asd_ids),
  SampleName = c(paste0("C", 1:5), paste0("A", 1:5)),
  stringsAsFactors = FALSE) %>%
  mutate(
    BaseDir  = file.path(data_dir, Group),
    Folder   = sprintf("filtered_cells_%s_BA24", ID),
    ExprFile = file.path(BaseDir, Folder, "filtered_continuous_cells.tsv.gz"),
    MetaBase = file.path(BaseDir, Folder, sprintf("meta_BA24_%s_%s", ID, Group)))

lr_file <- file.path(data_dir,
  "LR_CellPhoneDB+CellChatDB+CellTalkDB+Cellinker+CellCall.csv")
stopifnot(file.exists(lr_file))
lr_genes_df <- read.csv(lr_file, stringsAsFactors = FALSE)
colnames(lr_genes_df)[1:2] <- c("Ligand", "Receptor")
lr_genes_df <- subset(lr_genes_df,
  Ligand != "" & Receptor != "" & !is.na(Ligand) & !is.na(Receptor))
lr_genes_unique <- unique(c(lr_genes_df$Ligand, lr_genes_df$Receptor))

# ---- Section 1: expression aggregation ----

message("\n[1/5] Aggregating expression by cell-type pair ...")

expr_list_raw <- list()
for (cell in unique_cells) expr_list_raw[[cell]] <- list()
global_expressed_genes <- character()

for (i in seq_len(nrow(sample_info))) {
  s_name <- sample_info$SampleName[i]

  meta_xlsx <- paste0(sample_info$MetaBase[i], ".xlsx")
  meta_tsv  <- paste0(sample_info$MetaBase[i], ".tsv")
  if (file.exists(meta_xlsx)) {
    meta <- read_excel(meta_xlsx, sheet = 1)
  } else if (file.exists(meta_tsv)) {
    meta <- read.delim(meta_tsv, header = TRUE, check.names = FALSE)
  } else next

  cells_to_keep <- meta$cell[meta$cluster %in% unique_cells]
  if (length(cells_to_keep) == 0) next

  header_names <- names(fread(sample_info$ExprFile[i], nrows = 0))
  valid_cells  <- intersect(cells_to_keep, header_names)
  if (length(valid_cells) == 0) next

  dt <- fread(sample_info$ExprFile[i],
              select = c(header_names[1], valid_cells), showProgress = FALSE)
  setnames(dt, 1, "gene")
  dt[, gene := sub(".*\\|", "", gene)]
  dt_agg   <- dt[, lapply(.SD, sum, na.rm = TRUE), by = gene]
  full_mat <- as.matrix(dt_agg[, -1, with = FALSE])
  rownames(full_mat) <- dt_agg$gene

  gene_sums <- rowSums(dt_agg[, -1, with = FALSE], na.rm = TRUE)
  expressed  <- dt_agg$gene[gene_sums > 0]
  global_expressed_genes <- unique(c(global_expressed_genes, expressed))

  for (target_cluster in unique_cells) {
    cluster_valid_cells <- intersect(
      meta$cell[meta$cluster == target_cluster], colnames(full_mat))
    if (length(cluster_valid_cells) > 0) {
      pb_all <- if (length(cluster_valid_cells) == 1)
        full_mat[, cluster_valid_cells]
      else
        rowSums(full_mat[, cluster_valid_cells], na.rm = TRUE)
      pb_lr  <- pb_all[names(pb_all) %in% lr_genes_unique]
      res_df <- data.frame(Gene = names(pb_lr), Expression = pb_lr)
      colnames(res_df)[2] <- s_name
      expr_list_raw[[target_cluster]][[s_name]] <- res_df
    }
  }
  rm(dt, dt_agg, full_mat); gc()
}

expr_list <- list()
for (target_cluster in unique_cells) {
  if (length(expr_list_raw[[target_cluster]]) > 0) {
    combined_df <- Reduce(
      function(x, y) merge(x, y, by = "Gene", all = TRUE),
      expr_list_raw[[target_cluster]])
    rownames(combined_df) <- combined_df$Gene
    raw_matrix <- as.matrix(combined_df[, -1, drop = FALSE])
    raw_matrix[is.na(raw_matrix)] <- 0
    missing_samples <- setdiff(sample_info$SampleName, colnames(raw_matrix))
    if (length(missing_samples) > 0)
      raw_matrix <- cbind(raw_matrix,
        matrix(0, nrow(raw_matrix), length(missing_samples),
               dimnames = list(rownames(raw_matrix), missing_samples)))
    raw_matrix <- raw_matrix[, sample_info$SampleName, drop = FALSE]
    expr_list[[target_cluster]] <- raw_matrix
  }
}
rm(expr_list_raw); gc()

# ---- Section 2: LR limma differential analysis ----

message("\n[2/5] Ligand-receptor differential analysis (limma) ...")

design           <- model.matrix(~0 + factor(c(rep("Control", 5), rep("ASD", 5))))
colnames(design) <- c("Control", "ASD")
contrast.matrix  <- makeContrasts(ASD - Control, levels = design)

run_undirected_LR_analysis <- function(cA, cB, expr_A, expr_B, db) {
  vAB <- db %>%
    filter(Ligand %in% rownames(expr_A) & Receptor %in% rownames(expr_B)) %>%
    mutate(Direction = paste0(cA, " -> ", cB),
           Pair_Name = paste0(Ligand, "_", Receptor))
  vBA <- db %>%
    filter(Ligand %in% rownames(expr_B) & Receptor %in% rownames(expr_A)) %>%
    mutate(Direction = paste0(cB, " -> ", cA),
           Pair_Name = paste0(Ligand, "_", Receptor))
  ap <- bind_rows(vAB, vBA)
  if (nrow(ap) == 0) return(NULL)

  pm <- matrix(0, nrow = nrow(ap), ncol = ncol(expr_A),
    dimnames = list(paste0(ap$Direction, ":", ap$Pair_Name), colnames(expr_A)))
  for (k in seq_len(nrow(ap))) {
    if (ap$Direction[k] == paste0(cA, " -> ", cB)) {
      pm[k, ] <- sqrt(pmax(expr_A[ap$Ligand[k], ], 0) *
                      pmax(expr_B[ap$Receptor[k], ], 0))
    } else {
      pm[k, ] <- sqrt(pmax(expr_B[ap$Ligand[k], ], 0) *
                      pmax(expr_A[ap$Receptor[k], ], 0))
    }
  }

  fit <- eBayes(contrasts.fit(lmFit(pm, design), contrast.matrix))
  topTable(fit, number = Inf, sort.by = "P") %>%
    mutate(Unique_ID = rownames(.)) %>%
    left_join(ap %>% mutate(Unique_ID = paste0(Direction, ":", Pair_Name)),
              by = "Unique_ID") %>%
    mutate(Macro_Pair = paste0(cA, " <-> ", cB)) %>%
    select(Macro_Pair, Pair_Name, Direction, Ligand, Receptor, logFC, P.Value)
}

all_lr_list <- list()
for (pair in target_pairs) {
  if (!is.null(expr_list[[pair[1]]]) && !is.null(expr_list[[pair[2]]])) {
    res <- run_undirected_LR_analysis(
      pair[1], pair[2], expr_list[[pair[1]]], expr_list[[pair[2]]], lr_genes_df)
    if (!is.null(res)) all_lr_list[[paste0(pair[1], "_", pair[2])]] <- res
  }
}
final_top_LR_results <- bind_rows(all_lr_list) %>% arrange(P.Value)
message(sprintf("  L-R pairs tested: %d", nrow(final_top_LR_results)))

# ---- Section 3: LIONESS + limma for intracellular TF-target ----

message("\n[3/5] Intracellular LIONESS modelling and limma (|logFC|>0.15, P<0.05) ...")

data(dorothea_hs, package = "dorothea")
tf_interactions <- dorothea_hs %>%
  filter(confidence %in% c("A", "B", "C")) %>%
  select(tf, target, mor) %>% distinct()
original_directed_db <- tf_interactions %>%
  select(Source = tf, Target = target, mor) %>%
  mutate(Type = "TF-Target") %>% distinct()
all_prior_genes <- unique(c(original_directed_db$Source,
                            original_directed_db$Target))

all_prior_pairs <- original_directed_db %>%
  mutate(g1 = pmin(Source, Target), g2 = pmax(Source, Target),
         Pair = paste0(g1, "_", g2))
unique_pairs_for_matrix <- all_prior_pairs %>%
  select(g1, g2, Pair) %>% distinct()

meta_list  <- list()
expr_list2 <- list()
for (i in seq_len(nrow(sample_info))) {
  s_name <- sample_info$SampleName[i]
  meta_xlsx <- paste0(sample_info$MetaBase[i], ".xlsx")
  meta_tsv  <- paste0(sample_info$MetaBase[i], ".tsv")
  if (file.exists(meta_xlsx)) {
    tmp_meta <- read_excel(meta_xlsx, sheet = 1)
  } else if (file.exists(meta_tsv)) {
    tmp_meta <- read.delim(meta_tsv, header = TRUE, check.names = FALSE)
  } else next

  tmp_meta <- tmp_meta %>%
    filter(cluster %in% unique_cells) %>%
    mutate(Sample = s_name)
  if (nrow(tmp_meta) == 0) next

  header_names <- names(fread(sample_info$ExprFile[i], nrows = 0))
  valid_cells  <- intersect(tmp_meta$cell, header_names)
  if (length(valid_cells) == 0) next

  dt <- fread(sample_info$ExprFile[i],
              select = c(header_names[1], valid_cells), showProgress = FALSE)
  setnames(dt, 1, "gene")
  dt[, gene := sub(".*\\|", "", gene)]
  dt <- dt[gene %in% all_prior_genes]
  dt <- dt[!duplicated(dt$gene), ]
  norm_mat <- as.matrix(dt[, -1, with = FALSE])
  rownames(norm_mat) <- dt$gene

  expr_list2[[s_name]] <- norm_mat
  meta_list[[s_name]]  <- tmp_meta[tmp_meta$cell %in% valid_cells, ]
  rm(dt, norm_mat); gc()
}

meta <- bind_rows(meta_list)
common_genes  <- Reduce(intersect, lapply(expr_list2, rownames))
sc_expr_matrix <- do.call(
  cbind, lapply(expr_list2, function(x) x[common_genes, , drop = FALSE]))
N_total <- ncol(sc_expr_matrix)
rm(meta_list, expr_list2); gc()

netFun_fast <- function(x) {
  sd_vals   <- apply(x, 1, sd, na.rm = TRUE)
  keep_genes <- rownames(x)[!is.na(sd_vals) & sd_vals > 0]
  x_active   <- x[keep_genes, , drop = FALSE]
  all_genes  <- rownames(x)

  set.seed(12345)
  cor_full <- matrix(
    rnorm(length(all_genes)^2, mean = 0, sd = 1e-6),
    nrow = length(all_genes), ncol = length(all_genes),
    dimnames = list(all_genes, all_genes))
  diag(cor_full) <- 1

  if (length(keep_genes) > 1) {
    cor_active <- suppressWarnings(cor(t(x_active), method = "spearman"))
    set.seed(12345)
    cor_active[is.na(cor_active)] <-
      rnorm(sum(is.na(cor_active)), mean = 0, sd = 1e-6)
    cor_full[keep_genes, keep_genes] <- cor_active
  } else if (length(keep_genes) == 1) {
    cor_full[keep_genes, keep_genes] <- 1
  }
  return(cor_full)
}

agg_all <- netFun_fast(sc_expr_matrix)
master_pairs_df <- unique_pairs_for_matrix %>%
  filter(g1 %in% rownames(sc_expr_matrix) &
         g2 %in% rownames(sc_expr_matrix))
extract_index <- cbind(master_pairs_df$g1, master_pairs_df$g2)

tf_res_list <- list()
for (target_cluster in unique_cells) {
  samples <- unique(meta$Sample)
  edge_matrix <- matrix(0, nrow = nrow(master_pairs_df),
    ncol = length(samples),
    dimnames = list(master_pairs_df$Pair, samples))

  for (s in samples) {
    cells_to_remove <- meta$cell[
      meta$Sample == s & meta$cluster == target_cluster]
    if (length(cells_to_remove) >= 3) {
      agg_minus <- netFun_fast(
        sc_expr_matrix[, !colnames(sc_expr_matrix) %in% cells_to_remove,
                       drop = FALSE])
      net_diff <- (agg_all - agg_minus) *
        (N_total / length(cells_to_remove)) + agg_minus
      edge_matrix[, s] <- net_diff[extract_index]
    }
  }

  valid_samples <- samples[colSums(edge_matrix == 0) != nrow(edge_matrix)]
  if (length(valid_samples) < 4) next

  grp_f <- factor(
    ifelse(grepl("^C", valid_samples), "Control", "ASD"),
    levels = c("Control", "ASD"))
  des <- model.matrix(~0 + grp_f)
  colnames(des) <- levels(grp_f)

  fit <- eBayes(contrasts.fit(
    lmFit(edge_matrix[, valid_samples, drop = FALSE], des),
    makeContrasts(ASD - Control, levels = des)))

  sig_res <- topTable(fit, number = Inf, sort.by = "P") %>%
    rownames_to_column("Pair") %>%
    filter(P.Value < 0.05, abs(logFC) > 0.15) %>%
    inner_join(all_prior_pairs, by = "Pair", relationship = "many-to-many") %>%
    mutate(Cluster = target_cluster) %>%
    select(Cluster, TF = Source, Target, Delta_Score = logFC,
           P.Value, mor) %>%
    distinct()

  if (nrow(sig_res) > 0) tf_res_list[[target_cluster]] <- sig_res
}
sig_tf <- bind_rows(tf_res_list) %>% filter(P.Value < 0.05)
message(sprintf("  Significant TF-target edges: %d", nrow(sig_tf)))

# ---- Section 4: OmnipathR receptor → TF shortest paths ----

message("\n[4/5] OmnipathR receptor-to-TF shortest paths (<= 4 steps) ...")

suppressMessages({
  receptors    <- unique(intercell(categories = "receptor")$genesymbol)
  tfs          <- unique(transcriptional()$source_genesymbol)
  OPI_graph    <- interaction_graph(omnipath_interactions())
  dist_mat     <- distances(
    OPI_graph,
    v = intersect(receptors, V(OPI_graph)$name),
    to = intersect(tfs, V(OPI_graph)$name),
    mode = "out")
  receptor_tf_map <- as.data.frame(as.table(dist_mat)) %>%
    filter(!is.infinite(Freq), Freq > 0, Freq <= 4) %>%
    select(Receptor = Var1, TF = Var2) %>%
    distinct()
})
message(sprintf("  Receptor-to-TF edges retained: %d", nrow(receptor_tf_map)))

# Cascade assembly
sig_lr <- final_top_LR_results %>%
  filter(P.Value < 0.05) %>%
  separate(Direction, into = c("Sender", "Receiver"),
           sep = " -> ", remove = FALSE)

final_cascades <- sig_lr %>%
  inner_join(receptor_tf_map, by = "Receptor",
             relationship = "many-to-many") %>%
  inner_join(sig_tf, by = c("TF" = "TF", "Receiver" = "Cluster"),
             relationship = "many-to-many") %>%
  select(Macro_Pair, Direction, Sender, Receiver,
         Ligand, Receptor, TF, Target,
         LR_logFC = logFC, LR_Pval = P.Value.x,
         Net_DeltaScore = Delta_Score, Net_Pval = P.Value.y, mor) %>%
  distinct()
message(sprintf("  Assembled cascades: %d", nrow(final_cascades)))

# ---- Section 5: SFARI annotation and filtering ----

message("\n[5/5] SFARI enrichment and network pruning ...")

sfari_file <- file.path(data_dir, "SFARI-Gene_genes_export.csv")
if (!file.exists(sfari_file)) {
  warning("SFARI database not found. Download from https://gene.sfari.org ",
          "and place at data/SFARI-Gene_genes_export.csv")
}

sfari_db <- fread(sfari_file) %>%
  mutate(
    SFARI_Score = as.character(`gene-score`),
    SFARI_Score = ifelse(syndromic %in% c(1, "1", TRUE), "1", SFARI_Score)) %>%
  select(Gene = `gene-symbol`, Syndromic = syndromic, SFARI_Score) %>%
  distinct()

annotated <- final_cascades %>%
  mutate(Regulatory_Mode = case_when(
    LR_logFC > 0 & Net_DeltaScore > 0 & mor > 0  ~
      "Mode 1: Synergistic Positive Activation",
    LR_logFC > 0 & Net_DeltaScore < 0 & mor < 0  ~
      "Mode 2: Disinhibition-Mediated Activation",
    LR_logFC < 0 & Net_DeltaScore < 0 & mor > 0  ~
      "Mode 3: Cascading Positive Exhaustion",
    LR_logFC < 0 & Net_DeltaScore > 0 & mor < 0  ~
      "Mode 4: Synergistic Negative Suppression",
    LR_logFC > 0 & Net_DeltaScore > 0 & mor < 0  ~
      "Mode 5: Feedback Inhibitory Sensitization",
    LR_logFC > 0 & Net_DeltaScore < 0 & mor > 0  ~
      "Mode 6: Compensatory Activator Desensitization",
    LR_logFC < 0 & Net_DeltaScore < 0 & mor < 0  ~
      "Mode 7: Compensatory Disinhibition Rescue",
    LR_logFC < 0 & Net_DeltaScore > 0 & mor > 0  ~
      "Mode 8: Compensatory Activator Sensitization",
    TRUE ~ "Unknown")) %>%
  left_join(sfari_db %>%
    select(Gene, Ligand_SFARI = SFARI_Score) %>%
    distinct(Gene, .keep_all = TRUE), by = c("Ligand" = "Gene")) %>%
  left_join(sfari_db %>%
    select(Gene, Receptor_SFARI = SFARI_Score) %>%
    distinct(Gene, .keep_all = TRUE), by = c("Receptor" = "Gene")) %>%
  left_join(sfari_db %>%
    select(Gene, TF_SFARI = SFARI_Score) %>%
    distinct(Gene, .keep_all = TRUE), by = c("TF" = "Gene")) %>%
  left_join(sfari_db %>%
    select(Gene, Target_SFARI = SFARI_Score) %>%
    distinct(Gene, .keep_all = TRUE), by = c("Target" = "Gene"))

# Retain cascades anchored by at least two SFARI risk genes
dense_cascades <- annotated %>%
  rowwise() %>%
  mutate(SFARI_Hit_Count = sum(
    !is.na(c(Ligand_SFARI, Receptor_SFARI, TF_SFARI, Target_SFARI)))) %>%
  ungroup() %>%
  filter(SFARI_Hit_Count >= 2)
message(sprintf("  Cascades with >= 2 SFARI hits: %d", nrow(dense_cascades)))

# Highest-confidence subset: all four tiers are SFARI genes
jackpot_scored <- dense_cascades %>%
  filter(SFARI_Hit_Count == 4) %>%
  rowwise() %>%
  mutate(High_Confidence_Count = sum(
    c(Ligand_SFARI, Receptor_SFARI, TF_SFARI, Target_SFARI) == "1",
    na.rm = TRUE)) %>%
  ungroup()

pair_freq <- jackpot_scored %>%
  group_by(Macro_Pair) %>%
  summarise(Cascade_Count = n(), .groups = "drop")

final_golden_selection <- jackpot_scored %>%
  left_join(pair_freq, by = "Macro_Pair") %>%
  arrange(desc(Cascade_Count), desc(High_Confidence_Count),
          Regulatory_Mode, LR_Pval)

if (nrow(final_golden_selection) == 0) {
  stop("No cascades survived SFARI filtering. ",
       "Check SFARI database path or relax filtering criteria.")
}

# ---- Figure 1: landscape bar chart ----

message("\n[Figure 1/2] SFARI cascade landscape ...")

hit_summary <- dense_cascades %>%
  count(SFARI_Hit_Count) %>%
  mutate(
    Percentage = n / sum(n) * 100,
    Label = sprintf("%d\n(%.1f%%)", n, Percentage),
    Category = factor(
      case_when(
        SFARI_Hit_Count == 2 ~ "Dual-Hit",
        SFARI_Hit_Count == 3 ~ "Triple-Hit",
        SFARI_Hit_Count == 4 ~ "Quadruple-Hit"),
      levels = c("Dual-Hit", "Triple-Hit", "Quadruple-Hit")))

fig_landscape <- ggplot(hit_summary,
  aes(x = Category, y = n, fill = as.factor(SFARI_Hit_Count))) +
  geom_hline(yintercept = seq(0, max(hit_summary$n), length.out = 5),
             color = "#E5E7EB", linetype = "dashed", linewidth = 0.5) +
  geom_bar(stat = "identity", width = 0.45, alpha = 0.95,
           color = "#111827", linewidth = 0.6) +
  geom_text(aes(label = Label), vjust = -0.35, size = 4.2,
            fontface = "bold", color = "#1F2937", lineheight = 0.85) +
  scale_fill_manual(values = c("2" = "#4DBBD5", "3" = "#E64B35",
                               "4" = "#DC0000")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
  theme_classic() +
  theme(
    legend.position  = "none",
    axis.title.x     = element_blank(),
    axis.text.x      = element_text(size = 14, face = "bold",
                                    color = "#111827", margin = margin(t = 12)),
    axis.text.y      = element_text(size = 11, color = "#4B5563"),
    axis.title.y     = element_text(size = 14, face = "bold",
                                    color = "#111827", margin = margin(r = 15)),
    axis.line        = element_line(linewidth = 0.7, color = "#111827"),
    axis.ticks       = element_line(color = "#111827", linewidth = 0.7),
    plot.title       = element_text(size = 15, face = "bold", hjust = 0.5,
                                    color = "#111827", margin = margin(b = 20)),
    plot.margin      = margin(t = 20, r = 30, b = 15, l = 15)) +
  labs(title = "Distribution of ASD susceptibility genes in dysregulated cascades",
       y = "Count of identified cascades")

ggsave(file.path(out_dir, "Figure_Multilayer_Landscape.pdf"),
       plot = fig_landscape, width = 8, height = 6, device = cairo_pdf)

# ---- Figure 2: Sugiyama-layered network ----

message("\n[Figure 2/2] Sugiyama network ...")

extract_nodes <- function(df, gene_col, risk_col, prefix, layer) {
  df %>%
    select(gene_symbol = !!sym(gene_col), Risk = !!sym(risk_col)) %>%
    filter(!is.na(gene_symbol), gene_symbol != "", gene_symbol != "NA") %>%
    distinct(gene_symbol, .keep_all = TRUE) %>%
    mutate(name = paste0(prefix, "_", gene_symbol), Layer = layer)
}

nodes <- bind_rows(
  extract_nodes(final_golden_selection, "Ligand",   "Ligand_SFARI",   "Ligand",   1),
  extract_nodes(final_golden_selection, "Receptor", "Receptor_SFARI", "Receptor", 2),
  extract_nodes(final_golden_selection, "TF",       "TF_SFARI",       "TF",       3),
  extract_nodes(final_golden_selection, "Target",   "Target_SFARI",   "Target",   4)) %>%
  mutate(Risk = as.character(Risk)) %>%
  select(name, everything())

extract_edges <- function(df, from_col, to_col, from_pref, to_pref) {
  df %>%
    select(from_gene = !!sym(from_col), to_gene = !!sym(to_col)) %>%
    filter(!is.na(from_gene), from_gene != "", from_gene != "NA",
           !is.na(to_gene),   to_gene   != "", to_gene   != "NA") %>%
    mutate(from = paste0(from_pref, "_", from_gene),
           to   = paste0(to_pref,   "_", to_gene)) %>%
    select(from, to)
}

edges <- bind_rows(
  extract_edges(final_golden_selection, "Ligand", "Receptor", "Ligand", "Receptor"),
  extract_edges(final_golden_selection, "Receptor", "TF",    "Receptor", "TF"),
  extract_edges(final_golden_selection, "TF", "Target",       "TF", "Target")) %>%
  distinct() %>%
  left_join(nodes %>% select(name, Source_Risk = Risk),
            by = c("from" = "name"))

degree_calc <- bind_rows(
  edges %>% select(id = from),
  edges %>% select(id = to)) %>%
  count(id, name = "Degree")
nodes <- nodes %>%
  left_join(degree_calc, by = c("name" = "id")) %>%
  mutate(Degree = replace_na(Degree, 1))

g_layout_temp <- graph_from_data_frame(d = edges, directed = TRUE,
                                       vertices = nodes)
nodes$Sugiyama_Raw_X <- layout_with_sugiyama(
  g_layout_temp, layers = V(g_layout_temp)$Layer)$layout[, 1]
rm(g_layout_temp)

nodes <- nodes %>%
  arrange(Layer, Sugiyama_Raw_X) %>%
  group_by(Layer) %>%
  mutate(
    y_pos = (5 - Layer) + ifelse(row_number() %% 2 == 0, 0.14, -0.14),
    x_pos = (row_number() - mean(row_number())) * 0.75) %>%
  ungroup() %>%
  mutate(Show_Label = gene_symbol)

edges <- edges %>%
  left_join(nodes %>% select(name, x_from = x_pos), by = c("from" = "name")) %>%
  left_join(nodes %>% select(name, x_to   = x_pos), by = c("to"   = "name")) %>%
  mutate(dx = abs(x_to - x_from)) %>%
  group_by(from) %>%
  mutate(fan_idx = row_number() %% 4) %>%
  ungroup() %>%
  mutate(edge_group = case_when(
    dx <= 2.0            ~ fan_idx + 1,
    dx > 2.0 & dx <= 5.0 ~ fan_idx + 2,
    TRUE                 ~ fan_idx + 3))

graph_data  <- as_tbl_graph(graph_from_data_frame(
  d = edges, directed = TRUE, vertices = nodes))
risk_colors <- c("1" = "#D8383A", "2" = "#EFA355", "3" = "#5C9EB6")

layered_plot <- ggraph(graph_data, layout = "manual",
                       x = x_pos, y = y_pos) +
  geom_hline(yintercept = 1:4, color = "#EDF2F7",
             linetype = "dashed", linewidth = 0.8) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 1)),
    strength = 0.35, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, "mm"), end_cap = circle(4.6, "mm"),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 2)),
    strength = 0.45, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, "mm"), end_cap = circle(4.6, "mm"),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 3)),
    strength = 0.55, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, "mm"), end_cap = circle(4.6, "mm"),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 4)),
    strength = 0.65, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, "mm"), end_cap = circle(4.6, "mm"),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 5)),
    strength = 0.75, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, "mm"), end_cap = circle(4.6, "mm"),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 6)),
    strength = 0.85, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, "mm"), end_cap = circle(4.6, "mm"),
    show.legend = FALSE) +
  scale_edge_color_manual(values = risk_colors) +
  geom_node_point(aes(size = Degree), shape = 16, color = "#FFFFFF") +
  geom_node_point(aes(size = Degree, fill = Risk), shape = 21,
    color = "#FFFFFF", stroke = 1.2, alpha = 0.95) +
  scale_size_continuous(range = c(6, 16), guide = "none") +
  geom_node_text(aes(label = Show_Label), repel = TRUE, size = 8,
    color = "#1A2530", fontface = "bold", bg.color = "#FFFFFFEE",
    bg.r = 0.15, segment.color = "#CBD5E1", segment.size = 0.4,
    max.overlaps = Inf, min.segment.length = 0,
    force = 3.5, force_pull = 0.4) +
  scale_fill_manual(values = risk_colors, name = "SFARI Risk Category",
    drop = TRUE, labels = c("1" = "1/S", "2" = "2", "3" = "3")) +
  guides(fill = guide_legend(override.aes = list(size = 8))) +
  scale_y_continuous(limits = c(0.6, 4.2), breaks = 1:4,
    labels = c("Target Genes", "Transcription Factors",
               "Receptors", "Ligands")) +
  theme_void() +
  theme(
    legend.position      = "bottom",
    legend.box.margin    = margin(t = -40, b = 10),
    legend.title         = element_text(size = 22, face = "bold",
                                        color = "#2D3748",
                                        margin = margin(b = 12)),
    legend.text          = element_text(size = 20, color = "#4A5568",
                                        margin = margin(r = 20, l = 8)),
    legend.key.size      = unit(1.2, "cm"),
    plot.title           = element_text(size = 26, face = "bold",
                                        hjust = 0.5, color = "#111827",
                                        margin = margin(b = 15)),
    plot.background      = element_rect(fill = "#FFFFFF", color = NA),
    axis.text.y          = element_text(size = 18, face = "bold",
                                        color = "#4B5563", hjust = 0,
                                        margin = margin(r = 15)),
    plot.margin          = margin(t = 30, r = 40, b = 30, l = 20)) +
  coord_cartesian(clip = "off") +
  labs(title = "Dysregulated multi-layered regulatory cascades in ASD")

ggsave(file.path(out_dir, "Figure_Multilayer_Sugiyama_Network.pdf"),
       plot = layered_plot, width = 20, height = 13)

message("\nDone. Output in: ", out_dir)
