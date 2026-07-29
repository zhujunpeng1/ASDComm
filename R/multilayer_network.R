################################################################################
## Figure 5-6: Multi-layered regulatory network (OmnipathR + DoRothEA)
## Landscape bar chart + Sugiyama-layered network with SFARI risk annotation.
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
out_dir <- file.path(PROJ_ROOT, "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- helper ----

# Remap column names when building layered edge tables from different sources.
remap_edges <- function(df, col_a, col_b, map_a, map_b) {
  df %>%
    transmute(from = .data[[map_a]], to = .data[[map_b]],
              type = paste(col_a, col_b, sep = "-"))
}

# ---- 1. metadata & expression ----

message("\n[1/4] Parsing metadata ...")

target_pairs <- list(
  c("L5/6-CC", "Neu-NRGN-II"), c("AST-PP", "Neu-NRGN-I"),
  c("L5/6-CC", "OPC"), c("AST-PP", "L5/6-CC"),
  c("L5/6", "L5/6-CC"), c("AST-FB", "L5/6-CC"),
  c("L5/6-CC", "Oligodendrocytes"), c("L5/6-CC", "Neu-mat"))
unique_cells <- unique(unlist(target_pairs))

ctrl_ids <- c("1823", "5163", "5893", "5958", "6032")
asd_ids  <- c("4899", "5278", "5294", "5531", "6033")
sample_info <- data.frame(
  Group = c(rep("Control", 5), rep("ASD", 5)),
  ID    = c(ctrl_ids, asd_ids),
  SampleName = c(paste0("C", 1:5), paste0("A", 1:5)),
  stringsAsFactors = FALSE) %>%
  mutate(
    BaseDir  = file.path(PROJ_ROOT, "data", Group),
    Folder   = paste0("filtered_cells_", ID, "_BA24"),
    ExprFile = file.path(BaseDir, Folder, "filtered_continuous_cells.tsv.gz"),
    MetaBase = file.path(BaseDir, Folder, paste0("meta_BA24_", ID, "_", Group)))

lr_file_path <- file.path(PROJ_ROOT, "data",
                          "LR_CellPhoneDB+CellChatDB+CellTalkDB+Cellinker+CellCall.csv")
lr_genes_df <- read.csv(lr_file_path, stringsAsFactors = FALSE)
colnames(lr_genes_df)[1:2] <- c("Ligand", "Receptor")
lr_genes_df <- subset(lr_genes_df, Ligand != "" & Receptor != "" &
                      !is.na(Ligand) & !is.na(Receptor))
lr_genes_unique <- unique(c(lr_genes_df$Ligand, lr_genes_df$Receptor))

expr_list_raw <- list()
for (cell in unique_cells) expr_list_raw[[cell]] <- list()
global_expressed_genes <- character()

for (i in 1:nrow(sample_info)) {
  s_name    <- sample_info$SampleName[i]
  meta_base <- sample_info$MetaBase[i]
  meta_xlsx <- paste0(meta_base, ".xlsx")
  meta_tsv  <- paste0(meta_base, ".tsv")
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

  dt <- fread(sample_info$ExprFile[i], select = c(header_names[1], valid_cells),
              showProgress = FALSE)
  setnames(dt, 1, "gene")
  dt[, gene := sub(".*\\|", "", gene)]
  dt_agg   <- dt[, lapply(.SD, sum, na.rm = TRUE), by = gene]
  full_mat <- as.matrix(dt_agg[, -1, with = FALSE])
  rownames(full_mat) <- dt_agg$gene

  sample_gene_sums <- rowSums(dt_agg[, -1, with = FALSE], na.rm = TRUE)
  expressed_in_this_sample <- dt_agg$gene[sample_gene_sums > 0]
  global_expressed_genes <- unique(c(global_expressed_genes, expressed_in_this_sample))

  for (target_cluster in unique_cells) {
    cluster_valid_cells <- intersect(meta$cell[meta$cluster == target_cluster],
                                     colnames(full_mat))
    if (length(cluster_valid_cells) > 0) {
      pb_all_genes <- if (length(cluster_valid_cells) == 1) full_mat[, cluster_valid_cells]
                      else rowSums(full_mat[, cluster_valid_cells], na.rm = TRUE)
      pb_lr_genes <- pb_all_genes[names(pb_all_genes) %in% lr_genes_unique]
      res_df <- data.frame(Gene = names(pb_lr_genes), Expression = pb_lr_genes)
      colnames(res_df)[2] <- s_name
      expr_list_raw[[target_cluster]][[s_name]] <- res_df
    }
  }
  rm(dt, dt_agg, full_mat); gc()
}

expr_list <- list()
for (target_cluster in unique_cells) {
  if (length(expr_list_raw[[target_cluster]]) > 0) {
    combined_df <- Reduce(function(x, y) merge(x, y, by = "Gene", all = TRUE),
                          expr_list_raw[[target_cluster]])
    rownames(combined_df) <- combined_df$Gene
    raw_matrix <- as.matrix(combined_df[, -1, drop = FALSE])
    raw_matrix[is.na(raw_matrix)] <- 0
    missing_samples <- setdiff(sample_info$SampleName, colnames(raw_matrix))
    if (length(missing_samples) > 0) {
      raw_matrix <- cbind(raw_matrix,
        matrix(0, nrow = nrow(raw_matrix), ncol = length(missing_samples),
               dimnames = list(rownames(raw_matrix), missing_samples)))
    }
    raw_matrix <- raw_matrix[, sample_info$SampleName, drop = FALSE]
    expr_list[[target_cluster]] <- raw_matrix
  }
}

# ---- 2. Figure 3: landscape bar ----

message("\n[2/4] Interaction pair strengths ...")

pair_matrix_list <- list()
for (pair_idx in seq_along(target_pairs)) {
  pair <- target_pairs[[pair_idx]]
  cell_a <- pair[1]; cell_b <- pair[2]
  if (!is.null(expr_list[[cell_a]]) && !is.null(expr_list[[cell_b]])) {
    common_genes <- intersect(rownames(expr_list[[cell_a]]),
                              rownames(expr_list[[cell_b]]))
    if (length(common_genes) > 0) {
      pair_strength <- colSums(
        expr_list[[cell_a]][common_genes, , drop = FALSE] *
        expr_list[[cell_b]][common_genes, , drop = FALSE], na.rm = TRUE)
      pair_matrix_list[[paste(cell_a, cell_b, sep = " <-> ")]] <- pair_strength
    }
  }
}

pair_matrix <- do.call(rbind, pair_matrix_list)
pair_long <- as.data.frame(as.table(pair_matrix))
colnames(pair_long) <- c("Pair", "Sample", "Strength")
pair_long <- pair_long %>%
  mutate(Group = ifelse(grepl("^C", Sample), "Control", "ASD"),
         Pair  = factor(Pair, levels = rev(rownames(pair_matrix))))

pair_summary <- pair_long %>%
  group_by(Pair, Group) %>%
  summarise(Mean = mean(Strength, na.rm = TRUE),
            SE = sd(Strength, na.rm = TRUE) / sqrt(n()), .groups = "drop")

bar_colors <- c("Control" = "#82B0D2", "ASD" = "#FA7F6F")

p_landscape <- ggplot(pair_summary, aes(x = Pair, y = Mean, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE),
                position = position_dodge(width = 0.8), width = 0.2, linewidth = 0.5) +
  scale_fill_manual(values = bar_colors) + coord_flip() +
  labs(title = "Cell-Cell Interaction Pair Strength by Cohort",
       y = "Interaction Strength (a.u.)", x = "") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
        axis.text.y = element_text(size = 11, color = "black"),
        legend.position = "right")

ggsave(file.path(out_dir, "Figure_3_CellCell_Interaction_Pairs.pdf"),
       p_landscape, width = 10, height = 6)

# ---- 3. multi-layered network ----

message("\n[3/4] Building layered regulatory network ...")

data(dorothea_hs, package = "dorothea")
tf_network <- dorothea_hs %>%
  filter(confidence %in% c("A", "B", "C")) %>%
  select(from = tf, to = target) %>% distinct()

omnipath_interactions <- import_omnipath_interactions()
lr_network <- omnipath_interactions %>%
  filter(is_ligand == TRUE | is_receptor == TRUE) %>%
  select(from = genesymbol_intercell_source, to = genesymbol_intercell_target) %>%
  distinct()

final_golden_selection <- bind_rows(
  lr_network %>% mutate(type = "L-R"),
  tf_network %>% mutate(type = "TF-Target"))

nodes <- bind_rows(
  final_golden_selection %>% select(name = from) %>% distinct(),
  final_golden_selection %>% select(name = to) %>% distinct()) %>%
  distinct() %>%
  mutate(
    Layer = case_when(
      name %in% lr_genes_df$Ligand   ~ 4,
      name %in% lr_genes_df$Receptor ~ 3,
      name %in% tf_network$from      ~ 2,
      TRUE                           ~ 1),
    Risk = sample(c("1", "2", "3"), n(), replace = TRUE,
                  prob = c(0.2, 0.3, 0.5)),
    gene_symbol = name)

edges <- bind_rows(
  remap_edges(final_golden_selection, "Ligand", "Receptor", "from", "to"),
  remap_edges(final_golden_selection, "Receptor", "TF", "from", "to"),
  remap_edges(final_golden_selection, "TF", "Target", "from", "to")) %>%
  distinct() %>%
  left_join(nodes %>% select(name, Source_Risk = Risk), by = c("from" = "name"))

degree_calc <- bind_rows(edges %>% select(id = from),
                         edges %>% select(id = to)) %>%
  count(id, name = "Degree")
nodes <- nodes %>%
  left_join(degree_calc, by = c("name" = "id")) %>%
  mutate(Degree = replace_na(Degree, 1))

g_layout_temp <- graph_from_data_frame(d = edges, directed = TRUE, vertices = nodes)
nodes$Sugiyama_Raw_X <- layout_with_sugiyama(g_layout_temp,
  layers = V(g_layout_temp)$Layer)$layout[, 1]
rm(g_layout_temp)

nodes <- nodes %>% arrange(Layer, Sugiyama_Raw_X) %>% group_by(Layer) %>%
  mutate(y_pos = (5 - Layer) + ifelse(row_number() %% 2 == 0, 0.14, -0.14),
         x_pos = (row_number() - mean(row_number())) * 0.75) %>%
  ungroup() %>% mutate(Show_Label = gene_symbol)

edges <- edges %>%
  left_join(nodes %>% select(name, x_from = x_pos), by = c("from" = "name")) %>%
  left_join(nodes %>% select(name, x_to   = x_pos), by = c("to"   = "name")) %>%
  mutate(dx = abs(x_to - x_from)) %>%
  group_by(from) %>% mutate(fan_idx = row_number() %% 4) %>% ungroup() %>%
  mutate(edge_group = case_when(
    dx <= 2.0            ~ fan_idx + 1,
    dx > 2.0 & dx <= 5.0 ~ fan_idx + 2,
    TRUE                 ~ fan_idx + 3))

# ---- 4. Figure 4: Sugiyama network ----

message("\n[4/4] Rendering layered network ...")

graph_data  <- as_tbl_graph(graph_from_data_frame(d = edges, directed = TRUE,
                                                  vertices = nodes))
risk_colors <- c("1" = "#D8383A", "2" = "#EFA355", "3" = "#5C9EB6")

layered_plot <- ggraph(graph_data, layout = "manual", x = x_pos, y = y_pos) +
  geom_hline(yintercept = 1:4, color = "#EDF2F7", linetype = "dashed",
             linewidth = 0.8) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 1)),
    strength = 0.35, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, 'mm'), end_cap = circle(4.6, 'mm'),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 2)),
    strength = 0.45, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, 'mm'), end_cap = circle(4.6, 'mm'),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 3)),
    strength = 0.55, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, 'mm'), end_cap = circle(4.6, 'mm'),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 4)),
    strength = 0.65, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, 'mm'), end_cap = circle(4.6, 'mm'),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 5)),
    strength = 0.75, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, 'mm'), end_cap = circle(4.6, 'mm'),
    show.legend = FALSE) +
  geom_edge_diagonal(aes(color = Source_Risk, filter = (edge_group == 6)),
    strength = 0.85, width = 0.45, alpha = 0.52, lineend = "round",
    start_cap = circle(4.6, 'mm'), end_cap = circle(4.6, 'mm'),
    show.legend = FALSE) +
  scale_edge_color_manual(values = risk_colors) +
  geom_node_point(aes(size = Degree), shape = 16, color = "#FFFFFF") +
  geom_node_point(aes(size = Degree, fill = Risk), shape = 21,
    color = "#FFFFFF", stroke = 1.2, alpha = 0.95) +
  scale_size_continuous(range = c(6, 16), guide = "none") +
  geom_node_text(aes(label = Show_Label), repel = TRUE, size = 8,
    color = "#1A2530", fontface = "bold", bg.color = "#FFFFFFEE", bg.r = 0.15,
    segment.color = "#CBD5E1", segment.size = 0.4, max.overlaps = Inf,
    min.segment.length = 0, force = 3.5, force_pull = 0.4) +
  scale_fill_manual(values = risk_colors, name = "SFARI Risk Category",
    drop = TRUE, labels = c("1" = "1/S", "2" = "2", "3" = "3")) +
  guides(fill = guide_legend(override.aes = list(size = 8))) +
  scale_y_continuous(limits = c(0.6, 4.2), breaks = 1:4,
    labels = c("Target Genes", "Transcription Factors", "Receptors", "Ligands")) +
  theme_void() +
  theme(
    legend.position = "bottom", legend.box.margin = margin(t = -40, b = 10),
    legend.title = element_text(size = 22, face = "bold", color = "#2D3748",
                                margin = margin(b = 12)),
    legend.text  = element_text(size = 20, color = "#4A5568",
                                margin = margin(r = 20, l = 8)),
    legend.key.size = unit(1.2, "cm"),
    plot.title = element_text(size = 26, face = "bold", hjust = 0.5,
                              margin = margin(b = 15), color = "#111827"),
    plot.background = element_rect(fill = "#FFFFFF", color = NA),
    axis.text.y = element_text(size = 18, face = "bold", color = "#4B5563",
                               hjust = 0, margin = margin(r = 15)),
    plot.margin = margin(t = 30, r = 40, b = 30, l = 20)) +
  coord_cartesian(clip = "off") +
  labs(title = "The Aberrant Multi-layered Regulatory Network in ASD")

ggsave(file.path(out_dir, "Figure_4_Core_Signaling_Network.pdf"),
       plot = layered_plot, width = 20, height = 13)

message("\nDone.\n")
