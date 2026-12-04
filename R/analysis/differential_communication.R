# Case–control communication differences in ACC and PFC.

summarize_differential_communication <- function(workspace, out) {
  input <- file.path(workspace, "6组数据ASDComm结果")
  figinput <- file.path(workspace, "正文结果可视化_汉化版_20261103/结果3_ASD与正常组通讯差异/输入")
  canonical <- file.path(workspace, "outputs/论文结果_叙事整理_20261027/结果3_各脑区候选差异通讯/绘图代码与附件")
  sources <- summary <- nodes <- allstats <- candidates <- list()
  for (region in c("ACC", "PFC")) {
    matrices <- list()
    for (group in c("Control", "ASD")) {
      key <- paste(group, region, sep = "_")
      f <- file.path(input, paste0(key, "_Output_Matrices.RData"))
      e <- new.env()
      load(f, e)
      m <- get(paste0(key, "_communication"), e)
      stopifnot(isSymmetric(m, tol = 1e-12), length(rownames(m)) == 17)
      n <- sort(rownames(m))
      m <- m[n, n]
      diag(m) <- 0
      matrices[[group]] <- m
      sources[[key]] <- data.frame(file = normalizePath(f, winslash = "/"), md5 = unname(tools::md5sum(f)))
    }
    c <- matrices$Control
    a <- matrices$ASD
    d <- a - c
    ix <- lower.tri(d)
    module <- file.path(canonical, paste0("结果2_网络分布与差异分析__03_候选通讯棒棒糖图__",
      region), "attachments")
    x <- readRDS(file.path(module, "input_data.rds"))
    s <- x$results
    positions <- cbind(match(s$cell_1, n), match(s$cell_2, n))
    # The legacy matrices abbreviate Oligodendrocytes.
    if (anyNA(positions)) {
      alias <- function(v) sub("^Oligodendrocytes$", "Oligodendro", v)
      positions <- cbind(match(alias(s$cell_1), n), match(alias(s$cell_2), n))
    }
    stopifnot(!anyNA(positions), nrow(s) == 136, nrow(x$permuted_differences) == 100)
    observed <- d[positions]
    stopifnot(max(abs(s$ASD_minus_Control - observed)) < 1e-12, max(abs(s$Control_strength -
      c[positions])) < 1e-12, max(abs(s$ASD_strength - a[positions])) < 1e-12)
    null <- x$permuted_differences
    # Align observed edges to the columns in the permutation matrix.
    stopifnot(!is.null(colnames(null)), all(s$communication_pair %in% colnames(null)))
    null <- null[, s$communication_pair, drop = FALSE]
    p <- (1 + colSums(sweep(abs(null), 2, abs(observed) - 1e-12, FUN = ">=")))/101
    q <- p.adjust(p, "BH")
    stopifnot(max(abs(p - s$permutation_p_value)) < 1e-12, max(abs(q - s$adjusted_p_value)) <
      1e-12)
    s <- s[, c("communication_pair", "cell_1", "cell_2", "Control_strength", "ASD_strength",
      "ASD_minus_Control", "absolute_difference", "permutation_p_value", "adjusted_p_value",
      "number_at_least_as_extreme", "completed_permutations")]
    s$region <- region
    allstats[[region]] <- s
    hits <- s[p < 0.05, , drop = FALSE]
    candidates[[region]] <- hits[order(-abs(hits$ASD_minus_Control)), ]
    node <- data.frame(region = region, cell = n, Control_strength = rowSums(c), ASD_strength = rowSums(a),
      ASD_minus_Control = rowSums(d), percent_change = 100 * rowSums(d)/rowSums(c))
    graph <- readRDS(file.path(figinput, paste0("02_", region, "_细胞类型评分变化.rds")))$data
    stopifnot(max(abs(node$ASD_minus_Control - graph$ASD_minus_Control[match(n, graph$cell)])) <
      1e-12, max(abs(node$Control_strength - graph$Control_strength[match(n, graph$cell)])) <
      1e-12, max(abs(node$ASD_strength - graph$ASD_strength[match(n, graph$cell)])) < 1e-12)
    nodes[[region]] <- node
    global <- readRDS(file.path(figinput, "01_通讯总评分比较.rds"))$data
    g <- global[global$region == region, ]
    stopifnot(max(abs(c(sum(c[ix]), sum(a[ix])) - g$strength[match(c("Control", "ASD"), g$group)])) <
      1e-12)
    summary[[region]] <- data.frame(region = region, edges = 136, Control_total = sum(c[ix]),
      ASD_total = sum(a[ix]), difference = sum(d[ix]), percent_change = 100 * sum(d[ix])/sum(c[ix]),
      node_increase = sum(node$ASD_minus_Control > 0), node_decrease = sum(node$ASD_minus_Control <
        0), edge_increase = sum(observed > 0), edge_decrease = sum(observed < 0), candidate_count = nrow(hits),
      candidate_up = sum(hits$ASD_minus_Control > 0), candidate_down = sum(hits$ASD_minus_Control <
        0), min_p = min(p), min_q = min(q), BH_hits = sum(q < 0.05), global_permutation_p = (1 +
        sum(abs(rowSums(null)) >= abs(sum(d[ix])) - 1e-12))/101)
  }
  for (key in c("sources", "summary", "nodes", "allstats", "candidates")) write.csv(do.call(rbind,
    get(key)), file.path(out, paste0(key, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  jsonlite::write_json(list(raw_matrices_match_current_figures = TRUE, all_272_observed_edges_verified = TRUE,
    all_272_raw_p_and_BH_q_recomputed = TRUE, permutations_per_region = 100, strength_filter = 0,
    original_files_unchanged = TRUE), file.path(out, "verification.json"), pretty = TRUE, auto_unbox = TRUE)
  print(do.call(rbind, summary))
  print(do.call(rbind, nodes)[, c("region", "cell", "ASD_minus_Control", "percent_change")])
}

plot_differential_communication <- function(workspace, out) {
  draw_result(workspace, out, 3L, quote({
    # Draw at the original threefold design scale before placing the panels.
    SCALE <- 3
    total <- get_input(3, "01_通讯总评分比较")
    nodes <- get_input(3, "02_ACC与PFC细胞类型评分变化") + labs(fill = NULL, colour = NULL)
    x_scale <- nodes$scales$get_scales("x")
    x_scale$expand <- expansion(mult = c(0.09, 0.28))
    x_scale$breaks <- c(-1, 0, 1)
    value_label <- nodes$layers[[3]]
    value_label$mapping$x <- rlang::quo(ifelse(effect < 0, 0.065, effect + 0.065))
    value_label$mapping$hjust <- NULL
    value_label$aes_params$hjust <- 0
    heats <- lapply(c("ACC", "PFC"), function(r) get_input(3, paste0("03_", r, "_通讯差异热图")))
    heat_built <- lapply(heats, ggplot_build)
    axes <- lapply(heat_built, function(p) {
      axes <- p$layout$panel_params[[1]]
      list(x = axes$x$get_labels(), y = axes$y$get_labels())
    })
    stopifnot(identical(axes[[1]], axes[[2]]), length(axes[[1]]$x) == 17L)
    lolli_input <- get_input(3, "04_ACC与PFC候选差异通讯")
    lolli <- lapply(c("ACC", "PFC"), function(r) {
      p <- lolli_input[[r]]
      xs <- p$scales$get_scales("x")
      if (!is.null(xs)) xs$breaks <- c(0, 0.1, 0.2)
      p + theme(legend.box = "vertical")
    })
    lolli[[1]] <- lolli[[1]] + labs(x = NULL)
    lolli <- wrap_plots(lolli, ncol = 1, heights = c(3.3, 5), guides = "collect") & theme(legend.position = "bottom",
      legend.box = "vertical")
    single(3, "total_scores", 6.15, 6.4, total)
    single(3, "cell_type_score_changes", 8.59, 6.4, nodes, TRUE)
    plot_pdf(3, "acc_pfc_difference_heatmaps", 8.66, 8.8, function() {
      grid.newpage()
      left <- c(1.76, 5.25)
      cell <- 0.194
      bottom <- 3.7
      label_gp <- gpar(fontfamily = FONT, fontsize = 5.35 * SCALE)
      for (i in seq_along(heat_built)) {
        built <- heat_built[[i]]
        grid.text(c("ACC", "PFC")[i], x = cm(left[i] + 8.5 * cell), y = cm(7.48), gp = gpar(fontfamily = FONT,
          fontsize = 8.5 * SCALE, fontface = "bold"))
        for (layer in built$data[1:3]) {
          grid.rect(cm(left[i] + (layer$x - 0.5) * cell), cm(bottom + (layer$y - 0.5) *
          cell), width = cm(cell), height = cm(cell), gp = gpar(fill = layer$fill, col = "white",
          lwd = 0.32 * SCALE))
        }
        for (j in 1:17) grid.text(axes[[i]]$x[j], x = cm(left[i] + (j - 0.5) * cell), y = cm(bottom -
          0.08), rot = 90, just = "right", gp = label_gp)
        sig <- built$data[[4]]
        sig <- sig[!is.na(sig$label) & nzchar(sig$label), ]
        if (nrow(sig)) grid.text(sig$label, x = cm(left[i] + (sig$x - 0.5) * cell), y = cm(bottom +
          (sig$y - 0.5) * cell), gp = gpar(fontfamily = FONT, fontsize = 5.35 * SCALE))
      }
      grid.text(axes[[1]]$y, x = cm(left[1] - 0.08), y = cm(bottom + (seq_len(17) - 0.5) *
        cell), just = "right", gp = label_gp)
      legend_plot <- heats[[1]]
      legend_scale <- legend_plot$scales$get_scales("fill")$clone()
      legend_scale$breaks <- c(-0.15, 0, 0.15)
      legend_scale$labels <- c("−0.15", "0", "0.15")
      legend_plot <- legend_plot + legend_scale
      g <- make_grob(legend_plot + guides(fill = guide_colourbar(title = NULL, direction = "horizontal",
        barwidth = unit(3 * SCALE, "cm"), barheight = unit(1.5 * SCALE, "mm"))) + theme(legend.position = "bottom",
        legend.direction = "horizontal"), TRUE)
      legend <- g$grobs[[which(g$layout$name == "guide-box-bottom")]]
      pushViewport(viewport(y = cm(1.57), height = cm(0.9)))
      grid.draw(legend)
      popViewport()
      grid.text("Score difference", cm(4.33), cm(1.04), gp = gpar(fontfamily = FONT, fontsize = 7 *
        SCALE))
    })
    single(3, "candidate_edges_lollipop", 6.08, 8.8, lolli, TRUE)
    for (r in c("ACC", "PFC")) {
      for (stub in c("02_%s_细胞类型评分变化", "03_%s_通讯差异热图", "04_%s_候选差异通讯")) {
        n <- sprintf(stub, r)
        p <- get_input(3, n)
        if (startsWith(stub, "04")) p <- p[[r]]
        single(3, paste0(r, "_", c("cell_type_changes", "difference_heatmap", "candidate_edges")[as.integer(substr(stub,
          1, 2)) - 1L]), 15, 10, p)
      }
    }
  }))
}

run <- function(workspace, out, figures = FALSE) {
  summarize_differential_communication(workspace, out)
  if (figures)
    plot_differential_communication(workspace, out)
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
  thesis_main(forced_analysis = "differential_communication", code_dir = code_dir)
}
