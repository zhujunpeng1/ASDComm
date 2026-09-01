################################################################################
## LIANA inference + cross-framework benchmarking (ASDComm vs 6 LIANA methods)
## Phase I: run LIANA. Phase II: UpSet + bubble chart.
################################################################################

suppressPackageStartupMessages({
  library(liana)
  library(SingleCellExperiment)
  library(data.table)
  library(Seurat)
  library(tidyverse)
  library(openxlsx)
  library(ComplexHeatmap)
})

PROJ_ROOT <- getwd()
out_dir <- file.path(PROJ_ROOT, "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

TARGET_COHORT <- "Control"
TARGET_SAMPLE <- "1823"
LIANA_WORKDIR <- file.path(PROJ_ROOT, "data", TARGET_COHORT,
                           sprintf("filtered_cells_%s_BA24", TARGET_SAMPLE))

# ---- Phase I: LIANA ----

cat("\nPhase I: LIANA inference for sample", TARGET_SAMPLE, "...\n")

setwd(LIANA_WORKDIR)

meta_file <- sprintf("meta_BA24_%s_%s.xlsx", TARGET_SAMPLE, TARGET_COHORT)
if (!file.exists(meta_file)) stop(sprintf("Metadata not found: %s", meta_file))
meta_df <- openxlsx::read.xlsx(meta_file, sheet = 1, colNames = TRUE,
                               skipEmptyRows = TRUE)
colnames(meta_df) <- tolower(colnames(meta_df))
if (!"cell" %in% colnames(meta_df)) stop("No 'cell' column in metadata.")

expr_file <- "filtered_continuous_cells.tsv.gz"
dt <- fread(expr_file, showProgress = FALSE)
setnames(dt, 1, "gene")
dt[, gene := sub(".*\\|", "", gene)]
dt[, gene := gsub("_", "-", gene)]
dt_agg <- dt[, lapply(.SD, mean, na.rm = TRUE), by = gene]
expr_mat <- as.matrix(dt_agg[, -1, with = FALSE])
rownames(expr_mat) <- dt_agg$gene
rm(dt, dt_agg); gc()

common_cells <- intersect(colnames(expr_mat), meta_df$cell)
if (length(common_cells) == 0) stop("No cell overlap between expression and metadata.")
expr_mat <- expr_mat[, common_cells, drop = FALSE]
meta_df  <- meta_df[match(common_cells, meta_df$cell), , drop = FALSE]
rownames(meta_df) <- meta_df$cell
stopifnot(identical(colnames(expr_mat), meta_df$cell))

cat(sprintf("  %d genes x %d cells\n", nrow(expr_mat), ncol(expr_mat)))

counts_mat <- round(2^expr_mat - 1)
counts_mat[counts_mat < 0] <- 0

sce <- SingleCellExperiment(
  assays = list(counts = counts_mat, logcounts = expr_mat),
  colData = meta_df)
colData(sce)$cluster <- as.character(meta_df$cluster)

cat("  Batch 1: logfc, natmi, call_italk ...\n")
liana_res2 <- liana_wrap(sce = sce, method = c("logfc", "natmi", "call_italk"),
  idents_col = "cluster", assay = "logcounts", min_cells = 5, return_all = TRUE)

cat("  Batch 2: call_cellchat, connectome, sca ...\n")
liana_res1 <- liana_wrap(sce = sce, method = c("call_cellchat", "connectome", "sca"),
  idents_col = "cluster", assay = "logcounts", min_cells = 5, return_all = TRUE)

save(liana_res2, file = sprintf("liana_res2_%s_%s.RData", TARGET_SAMPLE, TARGET_COHORT))
save(liana_res1, file = sprintf("liana_res1_%s_%s.RData", TARGET_SAMPLE, TARGET_COHORT))
cat("  LIANA done.\n")

# ---- helper ----

extract_top_edges <- function(res_list) {
  strength_map <- c(
    "call_cellchat" = "prob", "cellchat" = "prob",
    "connectome" = "weight_sc", "sca" = "LRscore",
    "logfc" = "logfc_comb", "natmi" = "edge_specificity",
    "call_italk" = "score", "italk" = "score")

  bind_rows(lapply(names(res_list), function(m) {
    df <- res_list[[m]]
    if (!is.data.frame(df) || nrow(df) == 0) return(NULL)

    cand_cols <- c(
      if (!is.na(m) && m %in% names(strength_map)) strength_map[m],
      "score","italk_score","prob","cellchat_prob","weight_sc",
      "LRscore","logfc_comb","edge_specificity","strength")
    col_name <- intersect(cand_cols, colnames(df))[1]
    if (is.na(col_name)) return(NULL)

    src <- if ("source" %in% colnames(df)) "source" else "sender"
    tgt <- if ("target" %in% colnames(df)) "target" else "receiver"
    if (!src %in% colnames(df) || !tgt %in% colnames(df)) return(NULL)

    data.frame(s = as.character(df[[src]]), t = as.character(df[[tgt]]),
               v = abs(as.numeric(df[[col_name]]))) %>%
      filter(s != t) %>%
      mutate(pair = paste(pmin(s, t), pmax(s, t), sep = "_")) %>%
      group_by(pair) %>%
      summarise(score = sum(v, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(score)) %>%
      slice_head(n = 50) %>%
      mutate(method = m)
  }))
}

# ---- Phase II: benchmarking ----

cat("\nPhase II: Benchmarking ...\n")
setwd(out_dir)

all_results <- c(liana_res1, liana_res2)

if (!exists("Control_communication_1823")) {
  stop("Baseline matrix 'Control_communication_1823' not found. Run Case_study.R first.")
}
control_geom_matrix <- Control_communication_1823

# symmetrise ASDComm
cat("  [1/3] Extracting top edges ...\n")
top50_df   <- extract_top_edges(all_results)
liana_sets <- split(top50_df$pair, top50_df$method)

mat_geom_temp <- as.matrix(control_geom_matrix)
mat_geom_temp[lower.tri(mat_geom_temp, diag = TRUE)] <- NA

ac_detail <- as.data.frame(as.table(mat_geom_temp))
colnames(ac_detail)[1:3] <- c("Sender", "Receiver", "Score")
ac_detail <- ac_detail %>%
  filter(!is.na(Score)) %>%
  mutate(Sender = as.character(Sender), Receiver = as.character(Receiver)) %>%
  filter(Sender != Receiver) %>%
  mutate(Pair = paste(pmin(Sender, Receiver), pmax(Sender, Receiver), sep = "_")) %>%
  arrange(desc(Score)) %>% slice_head(n = 50)

ac_pairs <- ac_detail$Pair

# Figure 1: UpSet
cat("  [2/3] UpSet ...\n")

pretty_names <- c(
  "call_cellchat" = "CellChat",   "cellchat" = "CellChat",
  "connectome"    = "Connectome",
  "sca"           = "SCA",
  "logfc"         = "LogFC",
  "natmi"         = "NATMI",
  "call_italk"    = "iTALK",      "italk"   = "iTALK")
set_list <- c(list(ASDComm = ac_pairs), liana_sets)
names(set_list) <- ifelse(
  is.na(pretty_names[names(set_list)]),
  names(set_list),
  pretty_names[names(set_list)])

m_comb <- make_comb_mat(set_list)
ac_idx <- which(set_name(m_comb) == "ASDComm")
if (length(ac_idx) > 0) {
  m_comb <- m_comb[substr(comb_name(m_comb), ac_idx, ac_idx) == "1" |
                   comb_degree(m_comb) == 1]
}

pdf(file.path(out_dir, "Figure_1_UpSet_Framework_Overlap.pdf"),
    width = 12.0, height = 5.0)

ComplexHeatmap::draw(
  UpSet(m_comb,
    comb_order      = order(comb_size(m_comb), decreasing = TRUE),
    top_annotation  = upset_top_annotation(
      m_comb, add_numbers = TRUE,
      numbers_gp = gpar(fontsize = 10),
      gp = gpar(fill = "#69b3a2", col = NA),
      height = unit(4.5, "cm")),
    right_annotation = upset_right_annotation(
      m_comb, add_numbers = TRUE,
      gp = gpar(fill = "black"),
      bar_width = unit(4, "mm"),
      width = unit(2.5, "cm")),
    row_names_gp    = gpar(fontsize = 12, fontface = "bold"),
    pt_size         = unit(3, "mm"),
    lwd             = 2,
    column_title    = "Robustness and Specificity of ASDComm against LIANA Frameworks",
    column_title_gp = gpar(fontsize = 15, fontface = "bold")),
  padding = unit(c(10, 5, 5, 5), "mm"))
dev.off()

# Figure 2: bubble chart
cat("  [3/3] Bubble chart ...\n")

source_cell  <- "Microglia"
target_cells <- c("AST-FB", "AST-PP", "Oligodendrocytes", "OPC")
gold_pairs   <- paste0(pmin(source_cell, target_cells), " <=> ", pmax(source_cell, target_cells))

all_comm_df <- bind_rows(lapply(names(all_results), function(method_name) {
  df <- all_results[[method_name]]
  if (!is.data.frame(df) || nrow(df) == 0) return(NULL)
  cand_cols <- c("score","italk_score","prob","cellchat_prob",
                 "weight_sc","LRscore","logfc_comb","edge_specificity")
  col_name <- intersect(cand_cols, colnames(df))[1]
  if (is.na(col_name)) return(NULL)
  src <- if ("source" %in% colnames(df)) "source" else "sender"
  tgt <- if ("target" %in% colnames(df)) "target" else "receiver"
  df %>% mutate(s_raw = as.character(.data[[src]]),
                t_raw = as.character(.data[[tgt]]),
                strength_val = abs(as.numeric(.data[[col_name]])),
                method = method_name) %>%
    filter(s_raw != t_raw) %>%
    mutate(source = pmin(s_raw, t_raw), target = pmax(s_raw, t_raw)) %>%
    group_by(source, target, method) %>%
    summarise(aggregated_strength = sum(strength_val, na.rm = TRUE), .groups = "drop")
})) %>% filter(aggregated_strength > 0)

geom_df_all <- as.data.frame(as.table(as.matrix(control_geom_matrix)))
colnames(geom_df_all)[1:3] <- c("s_raw","t_raw","aggregated_strength")
geom_df_all <- geom_df_all %>%
  filter(!is.na(aggregated_strength)) %>%
  mutate(s_raw = as.character(s_raw), t_raw = as.character(t_raw)) %>%
  filter(s_raw != t_raw) %>%
  mutate(source = pmin(s_raw, t_raw), target = pmax(s_raw, t_raw),
         method = "asdcomm",
         aggregated_strength = as.numeric(aggregated_strength)) %>%
  group_by(source, target, method) %>%
  summarise(aggregated_strength = sum(aggregated_strength, na.rm = TRUE), .groups = "drop")
all_comm_df <- bind_rows(all_comm_df, geom_df_all)

method_stats <- all_comm_df %>%
  filter(is.finite(aggregated_strength)) %>% group_by(method) %>%
  summarise(min_str = min(aggregated_strength, na.rm = TRUE),
            max_str = max(aggregated_strength, na.rm = TRUE),
            median_agg_str = median(aggregated_strength, na.rm = TRUE)) %>%
  mutate(range = ifelse((max_str - min_str) == 0, 1, max_str - min_str),
         median_norm_str = (median_agg_str - min_str) / range)

final_long_table <- all_comm_df %>%
  filter((source == source_cell & target %in% target_cells) |
         (target == source_cell & source %in% target_cells)) %>%
  mutate(u_source = source_cell,
         u_target = ifelse(source == source_cell, target, source)) %>%
  select(-source, -target) %>% rename(source = u_source, target = u_target) %>%
  left_join(method_stats, by = "method") %>%
  mutate(normalized_strength = (aggregated_strength - min_str) / range)

plot_df <- final_long_table %>%
  mutate(interaction = paste0(pmin(source, target), " <=> ", pmax(source, target)),
    method_clean = case_when(
      grepl("asdcomm",  method, ignore.case = TRUE) ~ "ASDComm",
      grepl("cellchat", method, ignore.case = TRUE) ~ "CellChat",
      grepl("italk",    method, ignore.case = TRUE) ~ "iTALK",
      grepl("connectome",method, ignore.case = TRUE) ~ "Connectome",
      grepl("natmi",    method, ignore.case = TRUE) ~ "NATMI",
      grepl("logfc",    method, ignore.case = TRUE) ~ "LogFC",
      grepl("sca",      method, ignore.case = TRUE) ~ "SCA",
      TRUE ~ method)) %>%
  filter(interaction %in% gold_pairs) %>%
  group_by(method_clean, interaction) %>%
  summarise(is_strong = any(normalized_strength > median_norm_str), .groups = "drop")

plot_df$method_clean <- factor(plot_df$method_clean,
  levels = c(setdiff(unique(plot_df$method_clean), "ASDComm"), "ASDComm"))
plot_df$interaction  <- factor(plot_df$interaction, levels = gold_pairs)

asdcomm_pos <- which(levels(plot_df$method_clean) == "ASDComm")
asdcomm_color <- "#2A9D8F"
asdcomm_highlight_border <- "#1D7A6F"

p_bubble <- ggplot(plot_df, aes(x = interaction, y = method_clean)) +
  annotate("rect", xmin = -Inf, xmax = Inf,
    ymin = asdcomm_pos - 0.5, ymax = asdcomm_pos + 0.5,
    fill = "#E8F5E9", color = asdcomm_highlight_border, linewidth = 1.0,
    inherit.aes = FALSE) +
  geom_hline(yintercept = seq_along(levels(plot_df$method_clean)),
             color = "#F0F0F0", linewidth = 0.3) +
  geom_vline(xintercept = seq_along(levels(plot_df$interaction)),
             color = "#F0F0F0", linewidth = 0.3, linetype = "dashed") +
  geom_point(aes(fill = is_strong, size = is_strong), shape = 21,
             color = "black", stroke = 0.5) +
  scale_fill_manual(values = c("TRUE" = asdcomm_color, "FALSE" = "#E0E0E0"),
    labels = c("TRUE" = "Predicted", "FALSE" = "Not Detected"),
    name = "Prediction Status") +
  scale_size_manual(values = c("TRUE" = 10, "FALSE" = 5),
    labels = c("TRUE" = "Predicted", "FALSE" = "Not Detected"),
    name = "Prediction Status") +
  labs(title = "Cell-Cell Interaction Predictions",
       x = "Validated Cell-Cell Interaction Pairs",
       y = "Computational Method") +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 15, color = "black",
                              hjust = 0.5, margin = margin(b = 15)),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
    panel.background = element_blank(),
    axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 1, color = "black"),
    axis.text.y = element_text(
      face  = ifelse(levels(plot_df$method_clean) == "ASDComm", "bold", "plain"),
      color = ifelse(levels(plot_df$method_clean) == "ASDComm", asdcomm_color, "black"),
      size  = 12),
    axis.title.x = element_text(margin = margin(t = 15), face = "bold",
                                color = "black", size = 12),
    axis.title.y = element_text(margin = margin(r = 15), face = "bold",
                                color = "black", size = 12),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11, color = "black"),
    legend.text  = element_text(size = 10, color = "black"))

ggsave(file.path(out_dir, "Figure_2_Benchmarking_ASDComm_Bubble.pdf"),
       plot = p_bubble, width = 12.0, height = 5.5, dpi = 300, device = cairo_pdf)

cat("\nBenchmarking done.\n")