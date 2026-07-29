################################################################################
## Figure 1-2: Network topology and communication strength distributions
## Compares Control vs ASD communication networks.
################################################################################

library(CellChat)
library(igraph)
library(tidyverse)
library(moments)
library(patchwork)

PROJ_ROOT <- getwd()
out_dir <- file.path(PROJ_ROOT, "output")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- helpers ----

# Map total degree to visual node size (linear scaling, range 10-30).
compute_node_size <- function(mat) {
  deg <- rowSums(mat) + colSums(mat)
  sz <- 10 + 20 * ((deg - min(deg)) / (max(deg) - min(deg) + 1e-6))
  return(sz)
}

# Density histogram with median (dashed) and top-5% (dotted) markers.
plot_density_histogram <- function(vals, group_name, fill_col, line_col, xmax, ymax) {

  skew_val         <- skewness(vals)
  median_val       <- median(vals)
  top_5_percentile <- quantile(vals, 0.95)

  df_plot <- data.frame(Strength = vals)

  p <- ggplot(df_plot, aes(x = Strength)) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 55, fill = fill_col, color = "white", linewidth = 0.3, alpha = 0.8
    ) +
    geom_density(color = line_col, linewidth = 1.5, alpha = 0.8) +
    geom_vline(xintercept = median_val, color = "#555555",
               linetype = "dashed", linewidth = 0.8) +
    geom_vline(xintercept = top_5_percentile, color = "#333333",
               linetype = "dotted", linewidth = 1) +
    annotate("text", x = top_5_percentile, y = ymax * 0.08,
             label = paste0("Top 5%\n(", round(top_5_percentile, 3), ")"),
             hjust = -0.05, size = 5, color = "#333333", fontface = "bold") +
    annotate("label", x = xmax * 0.75, y = ymax * 0.90,
             label = paste0("Skewness = ", round(skew_val, 2)),
             color = "#333333", fill = "white", alpha = 0.9, size = 5,
             label.size = NA) +
    scale_x_continuous(limits = c(0, xmax), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, ymax * 1.05), expand = c(0, 0)) +
    theme_classic(base_family = "sans") +
    theme(
      plot.title   = element_text(face = "bold", size = 18, hjust = 0.5,
                                  margin = margin(b = 15)),
      axis.title.x = element_text(size = 14, face = "bold", margin = margin(t = 12)),
      axis.title.y = element_text(size = 14, face = "bold", margin = margin(r = 12)),
      axis.text    = element_text(size = 12, color = "black"),
      plot.margin  = margin(t = 15, r = 15, b = 15, l = 15, unit = "pt"),
      axis.line    = element_line(linewidth = 0.8, color = "black")
    ) +
    labs(title = paste("Distribution of Communication:", group_name),
         x = "Communication Strength", y = "Probability Density")

  return(p)
}

# ---- align ----

common_cells <- sort(intersect(
  rownames(Control_communication_1823),
  rownames(ASD_communication_5278)
))

mat_ctrl <- Control_communication_1823[common_cells, common_cells]
mat_asd  <- ASD_communication_5278[common_cells, common_cells]

diag(mat_ctrl) <- 0
diag(mat_asd)  <- 0

# ---- Figure 1: network topology ----

cat("\n[1/2] Network topology ...\n")

threshold_common <- 0.2

mat_ctrl_clean <- mat_ctrl
mat_ctrl_clean[mat_ctrl_clean < threshold_common] <- 0
mat_asd_clean <- mat_asd
mat_asd_clean[mat_asd_clean < threshold_common] <- 0

# raise to 1.5 to emphasise strong edges
plot_mat_ctrl <- mat_ctrl_clean ^ 1.5
plot_mat_asd  <- mat_asd_clean ^ 1.5

# mask upper triangle for single-arc presentation
plot_mat_ctrl[upper.tri(plot_mat_ctrl)] <- 0
plot_mat_asd[upper.tri(plot_mat_asd)]   <- 0

global_max_weight <- max(max(plot_mat_ctrl), max(plot_mat_asd))

node_size_ctrl <- compute_node_size(mat_ctrl_clean)
node_size_asd  <- compute_node_size(mat_asd_clean)

pdf(file.path(out_dir, "Compare_Network_Control_vs_ASD.pdf"), width = 16, height = 8)

try({
  par(mfrow = c(1, 2), family = "sans", mar = c(1, 1, 4, 1), cex = 1.2)

  netVisual_circle(plot_mat_ctrl,
    vertex.weight = node_size_ctrl, vertex.label.cex = 1.5,
    edge.weight.max = global_max_weight, edge.width.max = 12,
    title.name = "Control", arrow.size = 0, edge.curved = 0.1)

  netVisual_circle(plot_mat_asd,
    vertex.weight = node_size_asd, vertex.label.cex = 1.5,
    edge.weight.max = global_max_weight, edge.width.max = 12,
    title.name = "ASD", arrow.size = 0, edge.curved = 0.1)

  mtext("Intercellular Communication Network Comparison",
        side = 3, line = -2, outer = TRUE, cex = 1.8, font = 2)
}, silent = FALSE)

dev.off()

# ---- Figure 2: density profiles ----

cat("\n[2/2] Intensity distributions ...\n")

vals_ctrl <- mat_ctrl[lower.tri(mat_ctrl)]
vals_ctrl <- vals_ctrl[vals_ctrl > 0]
vals_asd <- mat_asd[lower.tri(mat_asd)]
vals_asd <- vals_asd[vals_asd > 0]

global_xmax <- max(c(vals_ctrl, vals_asd))
global_ymax <- max(density(vals_ctrl)$y, density(vals_asd)$y)

p_ctrl <- plot_density_histogram(vals_ctrl, "Control", "#69b3a2", "#404080",
                                 global_xmax, global_ymax)
p_asd  <- plot_density_histogram(vals_asd,  "ASD",     "#69b3a2", "#404080",
                                 global_xmax, global_ymax)

combined_plot <- p_ctrl + p_asd +
  plot_annotation(
    title = "Comparative Analysis of Communication Strength Distributions",
    theme = theme(plot.title = element_text(size = 22, face = "bold",
                                            hjust = 0.5, family = "sans")))

cairo_pdf(file.path(out_dir, "Compare_Distribution_Control_vs_ASD_Histograms.pdf"),
          width = 16, height = 7)
print(combined_plot)
dev.off()

cat("\nDone.\n")
