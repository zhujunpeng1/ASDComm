################################################################################
## Spatial specificity: chord diagrams + bar plots (fixed-threshold)
## Compares ACC (BA24) and PFC communication networks.
##
## Requires two communication matrices in the workspace:
##   ASD_comm_ACC — ASD communication matrix for ACC (BA24)
##   ASD_comm_PFC — ASD communication matrix for PFC
##   These are produced by Case_study.R. Assign them before sourcing this script.
################################################################################

library(CellChat)
library(igraph)
library(tidyverse)
library(circlize)
library(patchwork)
library(openxlsx)

PROJ_ROOT <- getwd()
out_dir   <- file.path(PROJ_ROOT, "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

stopifnot(exists("ASD_comm_ACC"), exists("ASD_comm_PFC"))

# ---- threshold and palette ----

fixed_threshold <- 0.20
cat(sprintf("Threshold: %.2f\n", fixed_threshold))

all_cell_types <- sort(unique(c(rownames(ASD_comm_PFC), rownames(ASD_comm_ACC))))
fresh_stable_17 <- c("#4E79A7","#A0CBE8","#F28E2B","#FFBE7D","#59A14F","#8CD17D",
                     "#B6992D","#F1CE63","#499894","#86BCB6","#E15759","#FF9D9A",
                     "#79706E","#BAB0AC","#D37295","#B07AA1","#9D7660")
my_color_palette <- fresh_stable_17[1:length(all_cell_types)]
names(my_color_palette) <- all_cell_types

# ---- helpers ----

filter_matrix_by_threshold <- function(comm_mat, threshold) {
  cell_types <- sort(intersect(rownames(comm_mat), colnames(comm_mat)))
  wt <- comm_mat[cell_types, cell_types]
  wt <- (wt + t(wt)) / 2
  diag(wt) <- 0
  wt[wt <= threshold] <- 0
  return(wt)
}

compute_communication_metrics <- function(comm_mat, region_name, threshold) {
  wt_filtered <- filter_matrix_by_threshold(comm_mat, threshold)
  data.frame(Cell      = rownames(wt_filtered),
             Num_Links = as.numeric(rowSums(wt_filtered > 0)),
             Info_Flow = as.numeric(rowSums(wt_filtered)),
             Group     = region_name)
}

plot_chord_diagram <- function(comm_mat_input, region_name, threshold) {
  cat(sprintf("Chord: %s ...\n", region_name))
  combined_weight <- filter_matrix_by_threshold(comm_mat_input, threshold)
  cell_types     <- rownames(combined_weight)
  current_colors <- my_color_palette[cell_types]

  pdf(file.path(out_dir, paste0("Network_ASD_Chord_", region_name, ".pdf")),
      width = 10, height = 10)
  circos.clear()
  circos.par(start.degree = 90, gap.after = 2, canvas.xlim = c(-1.6, 1.6),
             canvas.ylim = c(-1.6, 1.6), track.margin = c(0.01, 0.01))

  tryCatch({
    chordDiagram(combined_weight, symmetric = TRUE, grid.col = current_colors,
                 transparency = 0.4, order = cell_types, annotationTrack = "grid",
                 preAllocateTracks = 1)
    circos.trackPlotRegion(track.index = 1, panel.fun = function(x, y) {
      xlim <- get.cell.meta.data("xlim")
      sector.name <- get.cell.meta.data("sector.index")
      circos.text(mean(xlim), 0.2, sector.name, facing = "clockwise",
                  niceFacing = TRUE, adj = c(0, 0.5), cex = 1.3, font = 2)
    }, bg.border = NA)
    title(paste("Intercellular Communication:", region_name),
          cex.main = 1.8, line = -4)
  }, error = function(e) {
    message(paste("Chord error for", region_name, ":", e$message))
  })

  dev.off()
  circos.clear()
}

# ---- chord diagrams ----

plot_chord_diagram(ASD_comm_ACC, "ACC", fixed_threshold)
plot_chord_diagram(ASD_comm_PFC, "PFC", fixed_threshold)

# ---- bar plot ----

cat("\nBar plot ...\n")

df_acc <- compute_communication_metrics(ASD_comm_ACC, "ACC", fixed_threshold)
df_pfc <- compute_communication_metrics(ASD_comm_PFC, "PFC", fixed_threshold)

plot_data_abs <- rbind(df_acc, df_pfc)
plot_data_abs$Cell  <- factor(plot_data_abs$Cell,
                              levels = sort(unique(plot_data_abs$Cell)))
plot_data_abs$Group <- factor(plot_data_abs$Group, levels = c("ACC", "PFC"))
my_colors <- c("ACC" = "#00BFC4", "PFC" = "#F8766D")

p1 <- ggplot(plot_data_abs, aes(x = Cell, y = Num_Links, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = my_colors) +
  labs(title = "Number of Links", y = "Count", x = "") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "none",
        plot.margin = margin(t = 10, r = 5, b = 5, l = 10))

p2 <- ggplot(plot_data_abs, aes(x = Cell, y = Info_Flow, fill = Group)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), width = 0.7) +
  scale_fill_manual(values = my_colors) +
  labs(title = "Information Flow", y = "Sum of Interaction Strength", x = "") +
  theme_classic() +
  theme(axis.text.y = element_text(size = 10, color = "black"),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1, color = "black"),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
        legend.position = "none",
        plot.margin = margin(t = 10, r = 5, b = 5, l = 5))

ggsave(file.path(out_dir, "Barplot_ACC_vs_PFC.pdf"),
       p1 + p2 + plot_layout(guides = "collect") &
       theme(legend.position = "right", legend.title = element_text(face = "bold")),
       width = 14, height = 6)

# ---- Excel supplement ----

cat("\nExporting Excel supplement ...\n")

mat_acc <- filter_matrix_by_threshold(ASD_comm_ACC, fixed_threshold)
mat_pfc <- filter_matrix_by_threshold(ASD_comm_PFC, fixed_threshold)

df_acc_export <- cbind(Cell_Type = rownames(mat_acc), as.data.frame(mat_acc))
df_pfc_export <- cbind(Cell_Type = rownames(mat_pfc), as.data.frame(mat_pfc))
plot_data_export <- plot_data_abs %>% arrange(Group, Cell)

wb_supp <- createWorkbook()
title_style  <- createStyle(textDecoration = "bold", fontSize = 11, halign = "left")
header_style <- createStyle(textDecoration = "bold", halign = "center",
                            border = "TopBottom", borderColour = "black")
bottom_style <- createStyle(border = "bottom", borderColour = "black")
data_style   <- createStyle(halign = "center")

export_tables <- list(
  "Table_S1" = list(df = plot_data_export,
    caption = sprintf("Table S1. Links and information flow across cell types in ACC (BA24) and PFC (threshold = %.2f).",
                      fixed_threshold)),
  "Table_S2" = list(df = df_acc_export,
    caption = sprintf("Table S2. Filtered weight matrix for ACC (BA24) (threshold > %.2f).",
                      fixed_threshold)),
  "Table_S3" = list(df = df_pfc_export,
    caption = sprintf("Table S3. Filtered weight matrix for PFC (threshold > %.2f).",
                      fixed_threshold)))

for (sheet_name in names(export_tables)) {
  item <- export_tables[[sheet_name]]
  addWorksheet(wb_supp, sheet_name)
  writeData(wb_supp, sheet_name, item$caption, startRow = 1, startCol = 1)
  addStyle(wb_supp, sheet_name, title_style, rows = 1, cols = 1)
  writeData(wb_supp, sheet_name, item$df, startRow = 3, startCol = 1,
            headerStyle = header_style)
  data_end_row <- 3 + nrow(item$df)
  addStyle(wb_supp, sheet_name, data_style, rows = 4:data_end_row,
           cols = 1:ncol(item$df), gridExpand = TRUE)
  addStyle(wb_supp, sheet_name, bottom_style, rows = data_end_row,
           cols = 1:ncol(item$df), gridExpand = TRUE, stack = TRUE)
  setColWidths(wb_supp, sheet_name, cols = 1:ncol(item$df), widths = "auto")
}

saveWorkbook(wb_supp, file.path(out_dir, "Supplementary_Data_ACC_vs_PFC.xlsx"),
             overwrite = TRUE)

cat("\nDone.\n")
