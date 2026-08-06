################################################################################
## Figure 3-6: Cohort-level differential analysis (limma) + visualisation
## Heatmap, lollipop chart, global metrics, cell-type-specific bar plots.
################################################################################

library(limma)
library(dplyr)
library(tidyr)
library(pheatmap)
library(ggplot2)
library(grid)
library(ggrepel)
library(RColorBrewer)
library(scales)
library(patchwork)

PROJ_ROOT <- getwd()
out_dir <- file.path(PROJ_ROOT, "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- helpers ----

# Homogenise dimensions across a list of matrices: union all rownames, pad NAs with 0.
align_matrices <- function(mats) {
  all_cells <- sort(Reduce(union, lapply(mats, rownames)))
  lapply(mats, function(x) {
    x <- x[all_cells, all_cells, drop = FALSE]
    x[is.na(x)] <- 0
    x
  })
}

# Rebuild a symmetric matrix from an upper-triangular edge vector.
reconstruct_symmetric <- function(vals) {
  m <- matrix(NA, n_cells, n_cells, dimnames = list(cell_types, cell_types))
  m[idx] <- vals
  m[idx[, c(2, 1)]] <- vals
  return(m)
}

# Grouped bar with jittered individual points on top.
plot_bar_with_jitter <- function(data_summ, data_raw, mean_col, se_col,
                                 raw_col, y_lab, title_text) {
  ggplot() +
    geom_bar(data = data_summ, aes(x = Group, y = .data[[mean_col]], fill = Group),
             stat = "identity", width = 0.5, color = NA, alpha = 0.9) +
    geom_errorbar(data = data_summ,
      aes(x = Group, ymin = .data[[mean_col]] - .data[[se_col]],
          ymax = .data[[mean_col]] + .data[[se_col]]),
      width = 0.15, linewidth = 0.6, color = "grey30") +
    geom_jitter(data = data_raw, aes(x = Group, y = .data[[raw_col]]),
                width = 0.1, size = 2, shape = 21, fill = "white",
                color = "grey40", stroke = 0.5) +
    scale_fill_manual(values = fresh_colors) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = title_text, y = y_lab, x = NULL) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))
}

# ---- 1. data integration ----

cat("\n[1/5] Aligning matrices ...\n")

Control_comm_list <- list(
  Control_communication_1823, Control_communication_5163,
  Control_communication_5893, Control_communication_5958, Control_communication_6032)
ASD_comm_list <- list(
  ASD_communication_4899, ASD_communication_5278,
  ASD_communication_5294, ASD_communication_5531, ASD_communication_6033)

control_names <- paste0(c("C1_1823","C2_5163","C3_5893","C4_5958","C5_6032"), "_ACC")
asd_names     <- paste0(c("A1_4899","A2_5278","A3_5294","A4_5531","A5_6033"), "_ACC")

Control_comm <- align_matrices(Control_comm_list)
ASD_comm     <- align_matrices(ASD_comm_list)

cell_types <- rownames(Control_comm[[1]])
n_cells    <- length(cell_types)

idx        <- which(upper.tri(matrix(0, n_cells, n_cells)), arr.ind = TRUE)
edge_names <- paste(cell_types[idx[, 1]], cell_types[idx[, 2]], sep = "_")

extract_edge_weights <- function(comm_list) sapply(comm_list, function(m) m[idx])
edge_mat <- cbind(extract_edge_weights(Control_comm), extract_edge_weights(ASD_comm))
rownames(edge_mat) <- edge_names
colnames(edge_mat) <- c(control_names, asd_names)
edge_mat[is.na(edge_mat)] <- 0

# limma
group  <- factor(c(rep("Control", 5), rep("ASD", 5)))
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)

fit  <- lmFit(edge_mat, design)
fit2 <- contrasts.fit(fit, makeContrasts(ASD - Control, levels = design))
fit2 <- eBayes(fit2)
res  <- topTable(fit2, number = nrow(edge_mat), adjust.method = "none", sort.by = "none")
res$Edge <- rownames(res)
res  <- res %>% dplyr::select(-adj.P.Val)

Diff <- reconstruct_symmetric(res$logFC)
Pval <- reconstruct_symmetric(res$P.Value)

# ---- 2. Figure 1: heatmap ----

cat("\n[2/5] Heatmap ...\n")

COLOR_DIAG <- "#DDDDDD"

while (!is.null(dev.list())) dev.off()
pdf(file.path(out_dir, "Figure_1_Heatmap_Nature.pdf"), width = 12, height = 7)

tryCatch({
  display_limit <- 0.15
  Diff_plot <- Diff
  Diff_plot[Diff_plot > display_limit]  <- display_limit
  Diff_plot[Diff_plot < -display_limit] <- -display_limit
  Diff_plot[upper.tri(Diff_plot)] <- display_limit * 1.1
  diag(Diff_plot) <- NA

  sig_mask_plot <- Pval < 0.05
  sig_mask_plot[upper.tri(sig_mask_plot, diag = TRUE)] <- FALSE

  color_ramp <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(256)
  my_colors  <- c(color_ramp, "white")
  my_breaks  <- c(seq(-display_limit, display_limit, length.out = 257),
                  display_limit * 1.1 + 0.001)

  p <- pheatmap::pheatmap(
    Diff_plot, color = my_colors, breaks = my_breaks,
    main = "Global Alterations in Cell-Cell Communication",
    cluster_rows = FALSE, cluster_cols = FALSE,
    display_numbers = ifelse(sig_mask_plot, "*", ""),
    number_color = "black", fontsize_number = 20,
    na_col = COLOR_DIAG, border_color = "white",
    fontsize = 12, angle_col = 90, silent = TRUE)

  g <- p$gtable
  g$layout$clip <- "off"
  for (i in seq_along(g$grobs)) {
    if (!is.null(g$grobs[[i]]$vp)) g$grobs[[i]]$vp$clip <- "off"
  }

  idx_row <- which(g$layout$name == "row_names")[1]
  old_row_col <- g$layout[idx_row, "l"]
  g$grobs[[idx_row]]$just <- "right"
  g$grobs[[idx_row]]$hjust <- 1
  g$grobs[[idx_row]]$x <- unit(1, "npc") - unit(3, "mm")
  g$layout[idx_row, c("l", "r")] <- 1
  g$widths[old_row_col] <- unit(3, "mm")
  g$widths[1] <- unit(65, "mm")
  g$widths[length(g$widths)] <- unit(30, "mm")
  grid::grid.newpage()
  pushViewport(viewport(x = 0.5, width = 0.9))
  grid::grid.draw(g)
  popViewport()
}, error = function(e) { message("Heatmap failed: ", e$message) })

dev.off()

# ---- 3. Figure 2: lollipop ----

cat("\n[3/5] Lollipop chart ...\n")

plot_data <- res %>%
  filter(P.Value < 0.05) %>%
  arrange(P.Value) %>%
  slice_head(n = 20) %>%
  mutate(
    diff = logFC,
    pval = P.Value,
    Interaction = gsub("_", "<=>", Edge)
  ) %>%
  arrange(desc(pval)) %>%
  mutate(Interaction = factor(Interaction, levels = Interaction))

if (nrow(plot_data) > 0) {
  p_lollipop <- ggplot(plot_data, aes(x = diff, y = Interaction)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.7) +
    geom_segment(aes(xend = 0, yend = Interaction), linewidth = 1.2,
                 color = ifelse(plot_data$diff > 0, "#D6604D", "#4393C3")) +
    geom_point(aes(size = -log10(pval), color = ifelse(diff > 0, "#D6604D", "#4393C3")),
               alpha = 0.8) +
    scale_color_identity() +
    scale_size_continuous(range = c(4, 10), name = "-log10(P)") +
    labs(title = "Top Differential Cell-Cell Communication Edges",
         x = expression("log"[2] * " FC (ASD / Control)"), y = "") +
    theme_classic(base_size = 12) +
    theme(
      text = element_text(color = "black"),
      plot.title = element_text(face = "bold", size = 15, hjust = 0.5,
                                margin = margin(b = 15)),
      axis.line = element_line(linewidth = 0.8, color = "black"),
      axis.text.y = element_text(size = 11, color = "black",
                                 margin = margin(r = 5)),
      axis.title.x = element_text(size = 12, face = "bold",
                                  margin = margin(t = 15)),
      legend.position = "right")

  h <- max(4, nrow(plot_data) * 0.25)
  ggsave(file.path(out_dir, "Figure_2_Lollipop_Warm.pdf"),
         plot = p_lollipop, width = 5.5, height = h, device = cairo_pdf)
}

# ---- 4. Figure 3-4: global + cell-type metrics ----

cat("\n[4/5] Global and cell-specific metrics ...\n")

THRESHOLD_VAL <- 0.2
groups_global <- factor(c(rep("Control", 5), rep("ASD", 5)),
                        levels = c("Control", "ASD"))

df_raw <- data.frame(
  Group     = groups_global,
  LinkCount = colSums(edge_mat > THRESHOLD_VAL),
  Strength  = colSums(edge_mat * (edge_mat > THRESHOLD_VAL)))

df_summary <- df_raw %>%
  group_by(Group) %>%
  summarise(Mean_Links = mean(LinkCount),
            SE_Links = sd(LinkCount) / sqrt(n()),
            Mean_Strength = mean(Strength),
            SE_Strength = sd(Strength) / sqrt(n()))

fresh_colors <- c("Control" = "#82B0D2", "ASD" = "#FA7F6F")

p1 <- plot_bar_with_jitter(df_summary, df_raw, "Mean_Links", "SE_Links",
                           "LinkCount", "Count", "Number of Interactions")
p2 <- plot_bar_with_jitter(df_summary, df_raw, "Mean_Strength", "SE_Strength",
                           "Strength", "Strength (a.u.)", "Interaction Strength")

ggsave(file.path(out_dir, "Figure_3_Global_Metrics.pdf"),
       p1 + p2, width = 7.5, height = 4)

metrics_list <- list()
cells_A <- cell_types[idx[, 1]]
cells_B <- cell_types[idx[, 2]]

for (ct in cell_types) {
  relevant_rows <- which(cells_A == ct | cells_B == ct)
  if (length(relevant_rows) > 0) {
    sub_mat <- edge_mat[relevant_rows, , drop = FALSE]
    metrics_list[[ct]] <- data.frame(
      Cell = ct, Group = groups_global,
      Num_Links = colSums(sub_mat > THRESHOLD_VAL),
      Info_Flow = colSums(sub_mat * (sub_mat > THRESHOLD_VAL)))
  }
}

raw_df_cell <- do.call(rbind, metrics_list)
plot_data_abs <- raw_df_cell %>%
  group_by(Cell, Group) %>%
  summarise(Num_Links = mean(Num_Links), Info_Flow = mean(Info_Flow),
            .groups = "drop")
plot_data_abs$Cell  <- factor(plot_data_abs$Cell, levels = cell_types)
plot_data_abs$Group <- factor(plot_data_abs$Group, levels = c("Control", "ASD"))

my_colors_classic <- c("Control" = "#00BFC4", "ASD" = "#F8766D")

p3_flip <- ggplot(plot_data_abs, aes(x = Cell, y = Num_Links, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = my_colors_classic) + coord_flip() +
  labs(title = "Number of Links", y = "Count", x = "") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "none",
        plot.margin = margin(t = 5.5, r = 0, b = 5.5, l = 5.5))

p4_flip <- ggplot(plot_data_abs, aes(x = Cell, y = Info_Flow, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = my_colors_classic) + coord_flip() +
  labs(title = "Information Flow", y = "Sum of Strength", x = "") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right",
        plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 0))

ggsave(file.path(out_dir, "Figure_4_Cell_Specific_Metrics.pdf"),
       p3_flip + p4_flip + plot_layout(guides = "collect") &
       theme(legend.position = "right"), width = 8.5, height = 6)

cat("\nDone.\n")
