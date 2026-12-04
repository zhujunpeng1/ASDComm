# Regional differences in ACC and PFC communication.

summarize_regional_network_comparison <- function(workspace, out) {
  input <- file.path(workspace, "6组数据ASDComm结果")
  mat <- sources <- list()
  for (g in c("Control", "ASD")) for (r in c("ACC", "PFC")) {
    k <- paste(g, r, sep = "_")
    f <- file.path(input, paste0(k, "_Output_Matrices.RData"))
    e <- new.env()
    load(f, e)
    m <- get(paste0(k, "_communication"), e)
    n <- sort(rownames(m))
    m <- m[n, n]
    diag(m) <- 0
    mat[[k]] <- m
    sources[[k]] <- data.frame(file = normalizePath(f, winslash = "/"), md5 = unname(tools::md5sum(f)))
  }
  ij <- which(lower.tri(mat[[1]]), arr.ind = TRUE)
  summary <- nodes <- edges <- colors <- loto <- list()
  for (g in c("Control", "ASD")) {
    a <- mat[[paste0(g, "_ACC")]]
    p <- mat[[paste0(g, "_PFC")]]
    d <- p - a
    v <- d[ij]
    summary[[g]] <- data.frame(group = g, edges = length(v), Spearman = cor(a[ij], p[ij], method = "spearman"),
      Pearson = cor(a[ij], p[ij]), mean_abs = mean(abs(v)), median_abs = median(abs(v)), rms = sqrt(mean(v^2)),
      mean_signed = mean(v), PFC_higher = sum(v > 0), ACC_higher = sum(v < 0))
    nodes[[g]] <- data.frame(group = g, cell = n, ACC_score = rowSums(a), PFC_score = rowSums(p),
      difference = rowSums(d))
    edges[[g]] <- data.frame(group = g, cell_1 = n[ij[, 1]], cell_2 = n[ij[, 2]], ACC_score = a[ij],
      PFC_score = p[ij], difference = v, abs_difference = abs(v))
    colors[[g]] <- data.frame(group = g, total = 136, highlighted = sum(abs(v) >= 0.05), PFC_highlighted = sum(v >=
      0.05), ACC_highlighted = sum(v <= -0.05), other = sum(abs(v) < 0.05))
  }
  control <- edges$Control
  asd <- edges$ASD
  change <- data.frame(control[, c("cell_1", "cell_2")], normal_abs = control$abs_difference,
    ASD_abs = asd$abs_difference, change = asd$abs_difference - control$abs_difference)
  rel <- 100 * (summary$Control$mean_abs - summary$ASD$mean_abs)/summary$Control$mean_abs
  mask <- change$cell_1 == "L5/6-CC" | change$cell_2 == "L5/6-CC"
  contribution <- data.frame(set = c("Edges incident to L5/6-CC", "Other edges"), edges = c(sum(mask),
    sum(!mask)), normal_abs = c(mean(change$normal_abs[mask]), mean(change$normal_abs[!mask])),
    ASD_abs = c(mean(change$ASD_abs[mask]), mean(change$ASD_abs[!mask])))
  for (cell in n) {
    ids <- setdiff(n, cell)
    ix <- lower.tri(mat[[1]][ids, ids])
    rho <- sapply(c("Control", "ASD"), function(g) cor(mat[[paste0(g, "_ACC")]][ids, ids][ix],
      mat[[paste0(g, "_PFC")]][ids, ids][ix], method = "spearman"))
    loto[[cell]] <- data.frame(excluded = cell, normal_rho = rho[1], ASD_rho = rho[2], difference = rho[2] -
      rho[1])
  }
  source_nodes <- read.csv(file.path(workspace, "outputs/论文结果_叙事整理_20261027/结果2_ACC与PFC脑区特征/绘图代码与附件/结果4_脑区细胞通讯组织比较__05_脑区差值展示/attachments/Node_strength_difference_PFC_minus_ACC_values.csv"))
  for (g in c("Control", "ASD")) {
    s <- source_nodes[source_nodes$Group == g, ]
    stopifnot(max(abs(nodes[[g]]$difference - s$Strength_difference[match(n, s$Cell_type)])) <
      1e-12)
  }
  source_edges <- read.csv(file.path(workspace, "PPT图表调整_20261101/attachments/plotted_regional_differences.csv"))
  id <- function(d) paste(pmin(d$cell_1, d$cell_2), pmax(d$cell_1, d$cell_2), sep = "|")
  for (g in c("Control", "ASD")) {
    s <- source_edges[source_edges$Group == g, ]
    s$cell_1 <- s$Cell_1
    s$cell_2 <- s$Cell_2
    stopifnot(max(abs(edges[[g]]$difference - s$Difference[match(id(edges[[g]]), id(s))])) <
      1e-12)
  }
  for (x in c("summary", "nodes", "edges", "colors", "sources", "loto")) write.csv(do.call(rbind,
    get(x)), file.path(out, paste0(x, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(change, file.path(out, "absolute_gap_changes.csv"), row.names = FALSE)
  write.csv(contribution, file.path(out, "gap_contribution.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  info <- list(reduction_percent = rel, shrunk = sum(change$change < 0), expanded = sum(change$change >
    0), type_removal_all_higher = all(do.call(rbind, loto)$difference > 0), inputs_match_existing_figures = TRUE)
  jsonlite::write_json(info, file.path(out, "verification.json"), pretty = TRUE, auto_unbox = TRUE,
    digits = NA)
  print(do.call(rbind, summary))
  print(do.call(rbind, colors))
  print(contribution)
  print(info)
  print(data.frame(cell = n, normal = nodes$Control$difference, ASD = nodes$ASD$difference)[sign(nodes$Control$difference) !=
    sign(nodes$ASD$difference), ])
}

plot_regional_network_comparison <- function(workspace, out) {
  draw_result(workspace, out, 2L, quote({
    chord <- local({
      try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE)
      suppressPackageStartupMessages({
        library(ggplot2)
        library(circlize)
      })
      args <- file.path(ROOT, "结果2_ACC与PFC通讯模式比较/输入/弦图")
      if (!length(args) || length(args) > 2L) stop("Pass the figure folder and optional PPT image path")
      root <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
      x <- readRDS(file.path(root, "inputs", "network_input.rds"))
      global <- read.csv(file.path(root, "inputs", "global_strength.csv"), check.names = FALSE)
      frozen <- read.csv(file.path(root, "inputs", "regional_differences.csv"), check.names = FALSE)
      nodes <- x$cell_order
      stopifnot(length(nodes) == 17L, all(nodes %in% names(x$cell_palette)))
      palette <- x$cell_palette[nodes]
      groups <- c("Control", "ASD")
      COLOR_THRESHOLD <- 0.05
      differences <- setNames(lapply(groups, function(g) {
        acc <- x$matrices[[paste0(g, "_ACC")]][nodes, nodes]
        pfc <- x$matrices[[paste0(g, "_PFC")]][nodes, nodes]
        stopifnot(max(abs(acc - t(acc))) < 1e-12, max(abs(pfc - t(pfc))) < 1e-12)
        for (r in c("ACC", "PFC")) {
          m <- x$matrices[[paste0(g, "_", r)]][nodes, nodes]
          expected <- global$strength[global$region == r & global$group == g]
          stopifnot(length(expected) == 1L, abs(sum(m[upper.tri(m)]) - expected) < 1e-10)
        }
        pfc - acc
      }), groups)
      edge_list <- do.call(rbind, lapply(groups, function(g) {
        m <- differences[[g]]
        ij <- which(lower.tri(m), arr.ind = TRUE)
        v <- m[ij]
        data.frame(Group = g, Cell_1 = nodes[ij[, 1]], Cell_2 = nodes[ij[, 2]], Difference = v,
          Absolute_difference = abs(v), Higher = ifelse(v > 0, "PFC higher", "ACC higher"))
      }))
      stopifnot(nrow(edge_list) == 272L, all(edge_list$Absolute_difference > 0))
      edge_list$Highlighted <- edge_list$Absolute_difference >= COLOR_THRESHOLD
      edge_list$Color_group <- ifelse(edge_list$Highlighted, edge_list$Higher, "Other edges")
      key <- function(d) paste(d$Group, pmin(d$Cell_1, d$Cell_2), pmax(d$Cell_1, d$Cell_2),
        sep = "|")
      stopifnot(!anyDuplicated(key(edge_list)), !anyDuplicated(key(frozen)))
      stopifnot(max(abs(edge_list$Difference - frozen$Difference[match(key(edge_list), key(frozen))])) <
        1e-12)
      summary <- do.call(rbind, lapply(groups, function(g) {
        d <- edge_list[edge_list$Group == g, ]
        data.frame(Group = g, Edges = nrow(d), Mean_absolute_difference = mean(d$Absolute_difference),
          Total_absolute_difference = sum(d$Absolute_difference), PFC_higher = sum(d$Difference >
          0), ACC_higher = sum(d$Difference < 0))
      }))
      color_counts <- do.call(rbind, lapply(groups, function(g) {
        d <- edge_list[edge_list$Group == g, ]
        data.frame(Group = g, All_pairs = nrow(d), Highlighted_pairs = sum(d$Highlighted),
          PFC_highlighted = sum(d$Color_group == "PFC higher"), ACC_highlighted = sum(d$Color_group ==
          "ACC higher"), Other_pairs = sum(d$Color_group == "Other edges"), Threshold = COLOR_THRESHOLD)
      }))
      stopifnot(all(color_counts$All_pairs == 136), all(color_counts$Highlighted_pairs + color_counts$Other_pairs ==
        136), all(edge_list$Highlighted == (abs(edge_list$Difference) >= COLOR_THRESHOLD)))

      # Use common sector limits and draw ribbon widths in proportion to |PFC - ACC|.
      capacity <- apply(do.call(cbind, lapply(differences, function(m) rowSums(abs(m)))),
        1, max)
      capacity <- setNames(capacity, nodes)
      effect_colors <- c(`PFC higher` = "#3B8791", `ACC higher` = "#A2678A", `Other edges` = "#B4C9BC")
      ink <- "#233746"
      draw_panel <- function(g, record = FALSE) {
        d <- edge_list[edge_list$Group == g, ]
        ed <- data.frame(from = d$Cell_1, to = d$Cell_2, value = d$Absolute_difference)
        circos.clear()
        circos.par(start.degree = 90, gap.after = rep(3, length(nodes)), track.margin = c(0.001,
          0.001), cell.padding = c(0, 0, 0, 0), canvas.xlim = c(-1.38, 1.38), canvas.ylim = c(-1.32,
          1.32))
        links <- chordDiagram(ed, order = nodes, xmax = capacity, grid.col = palette, col = unname(effect_colors[d$Color_group]),
          transparency = 0.32, directional = 0, annotationTrack = "grid", annotationTrackHeight = 0.035,
          preAllocateTracks = list(track.height = 0.15), reduce = 0, scale = FALSE, link.border = NA,
          link.sort = TRUE, link.decreasing = FALSE, link.largest.ontop = TRUE)
        circos.trackPlotRegion(track.index = 1, bg.border = NA, panel.fun = function(x,
          y) {
          sector <- get.cell.meta.data("sector.index")
          circos.text(mean(get.cell.meta.data("xlim")), get.cell.meta.data("ylim")[1], translate(sector),
          facing = "clockwise", niceFacing = TRUE, adj = c(0, 0.5), cex = 0.64, col = ink,
          font = 2)
        })
        title(translate(g), line = 0.15, cex.main = 1.0625, family = HAN, col.main = ink)
        if (record) {
          stopifnot(nrow(links) == 136L)
          write.csv(links, file.path(root, "attachments", paste0("chord_links_", g, ".csv")),
          row.names = FALSE)
          slots <- data.frame(Group = g, Cell_type = nodes, Xmax = vapply(nodes, function(n) get.cell.meta.data("xlim",
          sector.index = n, track.index = 2)[2], numeric(1)), Start = vapply(nodes, function(n) get.cell.meta.data("cell.start.degree",
          sector.index = n, track.index = 2), numeric(1)), End = vapply(nodes, function(n) get.cell.meta.data("cell.end.degree",
          sector.index = n, track.index = 2), numeric(1)))
          write.csv(slots, file.path(root, "attachments", paste0("chord_sectors_", g, ".csv")),
          row.names = FALSE)
        }
        circos.clear()
      }
      draw_chords <- function(record = FALSE, include_legend = TRUE) {
        if (include_legend) layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1,
          0.17)) else layout(matrix(1:2, nrow = 1))
        par(mar = c(0.1, 0.1, 1.5, 0.1), oma = c(0, 0, 0, 0), family = FONT, xpd = NA)
        draw_panel("Control", record)
        draw_panel("ASD", record)
        if (include_legend) {
          par(mar = c(0, 0, 0, 0), family = FONT)
          plot.new()
          legend("top", inset = 0.015, legend = c("PFC higher (Δ ≥ 0.05)", "ACC higher (Δ ≤ −0.05)",
          "|Δ| < 0.05"), fill = effect_colors, border = NA, horiz = TRUE, bty = "n",
          cex = 1.5, text.col = ink, x.intersp = 0.65, y.intersp = 1.1)
          text(0.5, 0.12, "Δ = PFC − ACC     Chord width = |Δ|", cex = 1.22, col = ink)
        }
      }
      environment()
    })
    draw_chord_pair <- function() {
      layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.17))
      par(mar = c(0.1, 0.1, 1.5, 0.1), oma = c(0, 0, 0, 0), family = FONT, xpd = NA)
      chord$draw_panel("Control")
      chord$draw_panel("ASD")
      par(mar = rep(0, 4), family = FONT)
      plot.new()
      plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
      x <- c(0.2, 0.53, 0.82)
      for (i in 1:3) {
        rect(x[i] - 0.151, 0.71, x[i] - 0.129, 0.83, col = chord$effect_colors[i], border = NA)
        base_mixed(x[i], 0.77, c("PFC higher (Δ ≥ 0.05)", "ACC higher (Δ ≤ −0.05)",
          "|Δ| < 0.05")[i], cex = 0.75, col = chord$ink)
      }
      base_mixed(0.5, 0.27, "Δ = PFC − ACC     Chord width = |Δ|", cex = 0.75, col = chord$ink)
    }
    plot_pdf(2, "regional_difference_chords", 7.72, 6.2, draw_chord_pair)
    SCALE <- 3
    node <- get_input(2, "02_各细胞类型通讯评分脑区差异")
    node_x <- node$scales$get_scales("x")
    node_x$limits <- c(-2.65, 3.75)
    node_x$breaks <- -2:2
    overview <- get_input(2, "03_ACC与PFC整体通讯模式")
    single(2, "regional_cell_type_differences", 7.02, 6.2, node + labs(colour = NULL, fill = NULL,
      shape = NULL, size = NULL), TRUE)
    space_axis <- function(g, after_row, left_gap = 0.16) {
      g <- gtable::gtable_add_cols(g, cm(left_gap), pos = 5)
      gtable::gtable_add_rows(g, cm(0.13), pos = after_row)
    }
    scatter <- space_axis(overview$grobs[[1]], 11, 0.2)
    fix_scatter_ticks <- function(g) {
      if (inherits(g, "text") && any(g$label == "0.00", na.rm = TRUE) && any(g$label == "1.00",
        na.rm = TRUE)) {
        # Keep the shared end points clear where the two facet axes meet.
        g$label[g$label == "0.00" | g$label == "1.00"] <- c("0", "1")[match(g$label[g$label ==
          "0.00" | g$label == "1.00"], c("0.00", "1.00"))]
      }
      if (length(g$grobs)) g$grobs <- lapply(g$grobs, fix_scatter_ticks)
      if (length(g$children)) for (i in seq_along(g$children)) g$children[[i]] <- fix_scatter_ticks(g$children[[i]])
      g
    }
    single(2, "acc_pfc_score_scatter", 7.72, 5.15, fix_scatter_ticks(scatter))
    gap_plot <- space_axis(overview$grobs[[2]]$grobs[[2]], 10, 0.18)
    guide_index <- which(gap_plot$layout$name == "guide-box-bottom")
    original_guide <- gap_plot$grobs[[guide_index]]$grobs[[1]]
    line_keys <- original_guide$grobs[grep("^key-.*-1$", original_guide$layout$name)]
    stopifnot(length(line_keys) == 2L)
    # Place legend keys and labels by hand because the saved guide columns have unequal widths.
    gap_plot$grobs[[guide_index]] <- grid::grobTree(segmentsGrob(x0 = 0.29, x1 = 0.34, y0 = 0.5,
      y1 = 0.5, gp = line_keys[[1]]$gp), textGrob("Control", x = 0.36, y = 0.5, just = "left",
      gp = gpar(fontfamily = FONT, fontsize = 6 * SCALE)), segmentsGrob(x0 = 0.54, x1 = 0.59,
      y0 = 0.5, y1 = 0.5, gp = line_keys[[2]]$gp), textGrob("ASD", x = 0.61, y = 0.5, just = "left",
      gp = gpar(fontfamily = FONT, fontsize = 6 * SCALE)))
    single(2, "regional_gap_distribution", 7.02, 5.15, gap_plot)
  }))
}

run <- function(workspace, out, figures = FALSE) {
  summarize_regional_network_comparison(workspace, out)
  if (figures)
    plot_regional_network_comparison(workspace, out)
  invisible(out)
}

if (sys.nframe() == 0L) {
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  this_file <- normalizePath(sub("^--file=", "", arg), winslash = "/", mustWork = TRUE)
  if (.Platform$OS.type == "windows") {
    invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
  }
  code_dir <- dirname(dirname(dirname(this_file)))
  source(file.path(code_dir, "R", "main.R"), encoding = "UTF-8")
  thesis_main(forced_analysis = "regional_network_comparison", code_dir = code_dir)
}
