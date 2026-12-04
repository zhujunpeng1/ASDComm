# Communication networks and score distributions in six groups.

summarize_network_score_distribution <- function(workspace, out) {
  input <- file.path(workspace, "6组数据ASDComm结果")
  src <- file.path(workspace, "outputs/论文结果_叙事整理_20261027/结果1_六组网络与强度分布/绘图代码与附件/结果2_网络分布与差异分析__01_通讯强度分布/attachments/summary.csv")
  saved <- read.csv(src)
  saved_edges <- read.csv(file.path(dirname(src), "edges.csv"))
  rows <- nodes <- top_edges <- sources <- all_edges <- list()
  for (region in c("all", "ACC", "PFC")) for (group in c("Control", "ASD")) {
    key <- paste(group, region, sep = "_")
    f <- file.path(input, paste0(key, "_Output_Matrices.RData"))
    e <- new.env()
    load(f, envir = e)
    m <- get(paste0(key, "_communication"), envir = e)
    stopifnot(is.matrix(m), nrow(m) == 17L, max(abs(m - t(m))) < 1e-12)
    diag(m) <- 0
    w <- m[lower.tri(m)]
    v <- mean((w - mean(w))^2)
    d <- data.frame(region, group, edges = length(w), mean = mean(w), median = median(w), q95 = as.numeric(quantile(w,
      0.95)), skewness = mean((w - mean(w))^3)/v^1.5, minimum = min(w), maximum = max(w))
    s <- saved[saved$region == region & saved$group == group, ]
    stopifnot(abs(d$mean - s$mean) < 1e-12, abs(d$median - s$median) < 1e-12, abs(d$q95 - s$q95) <
      1e-12, abs(d$skewness - s$moment_skewness) < 1e-12)
    rows[[key]] <- d
    st <- rowSums(m)
    nd <- data.frame(region, group, cell = names(st), total_score = as.numeric(st), rank = rank(-st,
      ties.method = "min"))
    nodes[[key]] <- nd[order(nd$rank), ]
    ij <- which(lower.tri(m), arr.ind = TRUE)
    ed <- data.frame(region, group, cell_1 = rownames(m)[ij[, 1]], cell_2 = colnames(m)[ij[,
      2]], score = w)
    top_edges[[key]] <- head(ed[order(-ed$score), ], 5)
    ss <- saved_edges[saved_edges$region == region & saved_edges$group == group, ]
    id <- function(d) paste(pmin(d$cell_1, d$cell_2), pmax(d$cell_1, d$cell_2), sep = "|")
    stopifnot(nrow(ss) == 136L, setequal(id(ed), id(ss)), max(abs(ed$score - ss$strength[match(id(ed),
      id(ss))])) < 1e-12)
    all_edges[[key]] <- ed
    sources[[key]] <- data.frame(file = normalizePath(f, winslash = "/"), md5 = unname(tools::md5sum(f)))
  }
  for (z in c("rows", "nodes", "top_edges", "sources", "all_edges")) write.csv(do.call(rbind,
    get(z)), file.path(out, paste0(z, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  writeLines("All 816 edges, medians, 95th percentiles and skewness values match the verified plot inputs within 1e-12.",
    file.path(out, "numeric_verification.txt"), useBytes = TRUE)
  print(do.call(rbind, rows))
  print(do.call(rbind, lapply(nodes, head, 3)))
  print(do.call(rbind, lapply(top_edges, head, 1)))
}

plot_network_score_distribution <- function(workspace, out) {
  draw_result(workspace, out, 1L, quote({
    output <- dirs[1L]
    SCALE <- 1
    network <- local({
      MODULE_DIR <- file.path(ROOT, "结果1_六组通讯网络与评分分布/输入/网络")
      if (exists("MODULE_DIR", inherits = FALSE)) {
        module <- normalizePath(MODULE_DIR, winslash = "/")
      } else {
        sf <- Filter(function(p) is.character(p) && length(p) == 1L && nzchar(p), lapply(sys.frames(),
          function(e) e$ofile))
        f <- if (length(sf)) tail(sf, 1L)[[1L]] else sub("^--file=", "", grep("^--file=",
          commandArgs(FALSE), value = TRUE)[1L])
        module <- dirname(dirname(normalizePath(f, winslash = "/", mustWork = TRUE)))
      }
      input_dir <- file.path(module, "attachments", "input_matrices")
      output_dir <- file.path(ROOT, "结果1_六组通讯网络与评分分布/图")
      attachment_dir <- file.path(module, "attachments")
      selection <- read.csv(file.path(attachment_dir, "selection.csv"), stringsAsFactors = FALSE)
      selection <- list(regions = selection$region[selection$region != "overview"], overview = any(selection$region ==
        "overview"))
      regions <- c("all", "ACC", "PFC")
      network_names <- as.vector(rbind(paste0("Control_", regions), paste0("ASD_", regions)))
      cell_types <- c("L2/3", "L4", "L5/6", "L5/6-CC", "Neu-NRGN-I", "Neu-NRGN-II", "Neu-mat",
        "IN-PV", "IN-SST", "IN-SV2C", "IN-VIP", "AST-FB", "AST-PP", "OPC", "Oligodendrocytes",
        "Microglia", "Endothelial")
      matrices <- setNames(lapply(network_names, function(n) {
        e <- new.env(parent = emptyenv())
        load(file.path(input_dir, paste0(n, "_Output_Matrices.RData")), envir = e)
        key <- paste0(n, "_communication")
        if (!exists(key, envir = e, inherits = FALSE)) stop("Missing object: ", key)
        m <- as.matrix(get(key, envir = e))
        if (!is.numeric(m) || !identical(dim(m), c(17L, 17L)) || anyDuplicated(rownames(m)) ||
          anyDuplicated(colnames(m)) || !setequal(rownames(m), cell_types) || !setequal(colnames(m),
          cell_types)) stop("Invalid matrix: ", n)
        m <- m[cell_types, cell_types, drop = FALSE]
        if (any(!is.finite(m)) || !isSymmetric(m, tol = 1e-08) || any(m < 0)) stop("Invalid weights: ",
          n)
        diag(m) <- 0
        m
      }), network_names)

      # Use the score difference threshold for edge color.
      suppressPackageStartupMessages(library(CellChat))
      cell_types <- sort(cell_types)
      matrices <- lapply(matrices, function(m) m[cell_types, cell_types])
      idx <- which(lower.tri(matrices[[1]]), arr.ind = TRUE)
      stopifnot(nrow(idx) == 136L)
      DIFFERENCE_THRESHOLD <- 0.05
      POWER <- 1.5
      UP_COLOR <- "#D43F31"
      DOWN_COLOR <- "#5145CD"
      OTHER_COLOR <- "#238B82"
      colors <- setNames(CellChat::scPalette(17), cell_types)

      strengths <- lapply(matrices, rowSums)
      min_node <- min(unlist(strengths))
      max_node <- max(unlist(strengths))
      node_sizes <- lapply(strengths, function(x) 10 + 20 * (x - min_node)/(max_node - min_node))
      max_edge <- max(unlist(lapply(matrices, function(m) m[idx]^POWER)))
      deltas <- setNames(lapply(regions, function(r) matrices[[paste0("ASD_", r)]] - matrices[[paste0("Control_",
        r)]]), regions)
      max_delta <- max(abs(unlist(deltas)))
      tables <- setNames(lapply(regions, function(r) {
        a <- matrices[[paste0("ASD_", r)]][idx]
        c <- matrices[[paste0("Control_", r)]][idx]
        d <- a - c
        highlighted <- abs(d) >= DIFFERENCE_THRESHOLD
        data.frame(region = r, cell_1 = cell_types[idx[, 1]], cell_2 = cell_types[idx[,
          2]], ASD_strength = a, Control_strength = c, ASD_minus_Control = d, absolute_difference = abs(d),
          difference_threshold = DIFFERENCE_THRESHOLD, highlighted = highlighted, color = ifelse(!highlighted,
          OTHER_COLOR, ifelse(d > 0, UP_COLOR, DOWN_COLOR)))
      }), regions)
      render <- function(stem, w, h, draw) {
        cairo_pdf(file.path(output_dir, paste0(stem, ".pdf")), width = w, height = h, family = FONT)
        tryCatch(draw(), finally = dev.off())
        png(file.path(output_dir, paste0(stem, ".png")), width = w, height = h, units = "in",
          res = 180, type = "cairo")
        tryCatch(draw(), finally = dev.off())
      }
      labels <- translate(cell_types)
      angle <- 2 * pi * (seq_len(17) - 1)/17
      # Use one width scale for all panels. Highlighted edges have an opacity floor.
      SHARED_MIN_WIDTH <- 0.06
      SHARED_MAX_WIDTH <- 13
      SHARED_POWER <- 3
      all_scores <- unlist(lapply(matrices, function(m) m[idx]))
      shared_min <- min(all_scores)
      shared_max <- max(all_scores)
      normalized <- function(x) {
        if (shared_max == shared_min) return(rep(0.5, length(x)))
        (x - shared_min)/(shared_max - shared_min)
      }
      width_map <- function(x) SHARED_MIN_WIDTH + (SHARED_MAX_WIDTH - SHARED_MIN_WIDTH) *
        normalized(x)^SHARED_POWER
      alpha_map <- function(x) 0.24 + 0.71 * normalized(x)^1.2
      HIGHLIGHT_MIN_ALPHA <- 0.8
      panel <- function(r, group) {
        tab <- tables[[r]]
        values <- tab[[paste0(group, "_strength")]]
        widths <- width_map(values)
        alpha <- alpha_map(values)
        # Use teal for control edges and ASD edges below the difference threshold.
        color_values <- if (group == "ASD") tab$color else rep(OTHER_COLOR, 136)
        emphasized <- if (group == "ASD") tab$highlighted else rep(FALSE, 136)
        alpha[emphasized] <- pmax(alpha[emphasized], HIGHLIGHT_MIN_ALPHA)
        ord <- order(emphasized, values)
        edges <- data.frame(from = tab$cell_1[ord], to = tab$cell_2[ord])
        g <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = data.frame(name = cell_types))
        stopifnot(igraph::ecount(g) == 136L, all(widths > 0), max(widths) <= SHARED_MAX_WIDTH +
          1e-08)
        igraph::E(g)$color <- vapply(ord, function(k) adjustcolor(color_values[k], alpha.f = alpha[k]),
          character(1))
        igraph::E(g)$width <- 0.035 + widths[ord] * 0.26
        ns <- (node_sizes[[paste0(group, "_", r)]] / 30 * 15 + 5) * 0.55
        coords <- igraph::layout_in_circle(g)
        plot(g, layout = coords, rescale = FALSE, xlim = c(-1.6, 1.6), ylim = c(-1.16, 1.16),
          asp = 1, vertex.color = colors, vertex.frame.color = colors, vertex.size = ns,
          vertex.label = NA, edge.arrow.size = 0, edge.curved = 0.1, margin = 0, cex.main = 1.6,
          main = NULL)
        for (k in seq_len(17)) {
          adjx <- if (coords[k, 1] > 0.12) 0 else if (coords[k, 1] < -0.12) 1 else 0.5
          # Avoid overlap between the NRGN labels.
          label_y <- coords[k, 2] * 1.18 - if (labels[k] == "Neu-NRGN-I") 0.18 else 0
          text(coords[k, 1] * 1.18, label_y, labels[k], adj = c(adjx, 0.5),
               cex = 0.46, col = "#232D37", family = FONT, xpd = NA)
        }
      }
      footer <- function(compact = FALSE) {
        if (compact) {
          legend_top <- grconvertY(-1.38, from = "user", to = "ndc")
          legend_height <- 0.65/dev.size("in")[2]
          legend_box <- c(0.04, 0.96, max(0.005, legend_top - legend_height), legend_top)
        } else {
          legend_box <- c(0.04, 0.96, 0.005, 0.075)
        }
        par(oma = rep(0, 4), fig = legend_box, new = TRUE, mar = rep(0, 4))
        plot.new()
        legend("center", legend = translate(c("ASD increased", "ASD decreased", "Other edges")),
          col = c(UP_COLOR, DOWN_COLOR, OTHER_COLOR), lwd = 3, bty = "n", horiz = TRUE,
          cex = 1.3, xpd = NA)
      }
      environment()
    })

    dist <- get_input(1, "02_六组通讯评分分布")$six_networks
    config <- get_input(1, "分布输入")$config
    levels_order <- c("all Control", "all ASD", "ACC Control", "ACC ASD", "PFC Control", "PFC ASD")
    panel_labels <- c("Control | Pooled", "ASD | Pooled", "Control | ACC", "ASD | ACC", "Control | PFC",
      "ASD | PFC")
    add_panel <- function(data) {
      if (!is.data.frame(data) || !all(c("region", "group") %in% names(data))) return(data)
      data$panel <- factor(paste(data$region, data$group), levels = levels_order, labels = panel_labels)
      data
    }
    dist$data <- add_panel(dist$data)
    for (i in seq_along(dist$layers)) dist$layers[[i]]$data <- add_panel(dist$layers[[i]]$data)
    stats <- dist$layers[[5]]$data
    dist$layers[[5]]$data$label <- sprintf("Skew %.2f\nMedian %.3f\nP95 %.3f", stats$moment_skewness,
      stats$median, stats$q95)
    dist$layers[[5]]$mapping$y <- rlang::new_quosure(config$ymax * 0.95, rlang::empty_env())
    dist <- dist + facet_wrap(~panel, ncol = 2) + labs(linetype = NULL) + scale_x_continuous(limits = c(0,
      1), breaks = c(0, 0.5), expand = c(0, 0)) + theme(strip.text = element_text(size = 5,
      margin = margin(1, 0, 1, 0)), panel.spacing = unit(1, "mm"), legend.position = "bottom")
    dist <- styled(dist, dense = TRUE) + theme(strip.text = element_text(size = 5, margin = margin(1,
      0, 1, 0)), panel.spacing = unit(2, "mm"), legend.position = "bottom", axis.line = element_line(linewidth = 0.34),
      axis.ticks = element_line(linewidth = 0.29))
    dist$layers[[1]]$aes_params$linewidth <- 0.14
    dist$layers[[2]]$aes_params$linewidth <- 0.55
    dist$layers[[3]]$aes_params$linewidth <- 0.26
    dist$layers[[4]]$aes_params$linewidth <- 0.26
    dist$layers[[5]]$aes_params$size <- 3.9/ggplot2::.pt
    size_labels <- function(g, role = "") {
      if (inherits(g, "text")) {
        if (grepl("strip", role)) g$gp$fontsize <- 4.7 else if (grepl("panel", role)) g$gp$fontsize <- 3.6 else if (grepl("axis-",
          role)) g$gp$fontsize <- 4.3 else if (grepl("guide|legend", role)) g$gp$fontsize <- 4.6 else if (grepl("xlab|ylab",
          role)) g$gp$fontsize <- 5.5
      }
      if (length(g$grobs)) for (i in seq_along(g$grobs)) {
        tag <- if (!is.null(g$layout$name)) g$layout$name[i] else ""
        g$grobs[[i]] <- size_labels(g$grobs[[i]], paste(role, tag))
      }
      if (length(g$children)) for (i in seq_along(g$children)) g$children[[i]] <- size_labels(g$children[[i]],
        role)
      g
    }
    cairo_pdf(file.path(output, "score_distributions.pdf"), width = 6.65/2.54, height = 11.7/2.54,
      family = FONT, pointsize = 8)
    grid.newpage()
    g <- normalize_grid(translate_grob(ggplotGrob(dist)), dense = TRUE)
    g <- apply_fonts(size_labels(g))

    # Inset the distributions to match the enlarged network circles. Keep the x ticks and
    # label with the axis.
    top_pad <- 0.105
    bottom_pad <- 0.105
    panel_fraction <- 1 - top_pad - bottom_pad
    panel_rows <- sort(unique(g$layout$t[startsWith(g$layout$name, "panel-")]), decreasing = TRUE)
    for (row in panel_rows) {
      height <- g$heights[row]
      below <- if (row == panel_rows[1]) {
        g$layout$b[match("xlab-b", g$layout$name)]
      } else {
        row + 1L
      }
      g$heights[row] <- height * panel_fraction
      g <- gtable::gtable_add_rows(g, height * bottom_pad, pos = below)
      g <- gtable::gtable_add_rows(g, height * top_pad, pos = row - 1L)
    }
    grid.draw(g)
    grid.force()

    # Use the density panel boundaries and reuse the same title grobs on the left.
    cell_y <- function(cell, y) {
      cell_path <- with(cell, sprintf("%s.%d-%d-%d-%d", name, t, l, b, r))
      seekViewport(cell_path)
      deviceLoc(unit(0.5, "npc"), unit(y, "npc"), valueOnly = TRUE)$y/dev.size("in")[2]
    }
    first_in_row <- function(prefix) {
      cells <- g$layout[startsWith(g$layout$name, prefix), ]
      cells <- cells[order(cells$t, cells$l), ]
      cells[!duplicated(cells$t), ]
    }
    panels <- first_in_row("panel-")
    title_indices <- which(startsWith(g$layout$name, "strip-t-"))
    title_indices <- title_indices[order(g$layout$t[title_indices], g$layout$l[title_indices])]
    titles <- g$layout[title_indices, ]
    stopifnot(nrow(panels) == 3L, nrow(titles) == 6L)
    row_y <- lapply(seq_len(3L), function(i) {
      plot_y <- c(cell_y(panels[i, ], 0), cell_y(panels[i, ], 1))
      full_height <- diff(plot_y)/panel_fraction
      plot_y + full_height * c(-bottom_pad, top_pad)
    })
    title_y <- lapply(seq_len(6L), function(i) {
      c(cell_y(titles[i, ], 0), cell_y(titles[i, ], 1))
    })
    dev.off()

    cairo_pdf(file.path(output, "six_networks.pdf"), width = 8.3/2.54, height = 11.7/2.54, family = FONT,
      pointsize = 8)
    par(mar = rep(0, 4), oma = rep(0, 4), family = FONT, cex = 1)
    groups <- c("Control", "ASD")
    columns <- list(c(0.055, 0.5), c(0.5, 0.945))
    for (i in seq_along(network$regions)) {
      for (j in seq_along(groups)) {
        par(fig = c(columns[[j]], row_y[[i]]), new = i > 1L || j > 1L)
        network$panel(network$regions[i], groups[j])
      }
    }
    par(fig = c(0.02, 0.98, 0.016, 0.057), new = TRUE, mar = rep(0, 4), family = HAN)
    plot.new()
    legend("center", legend = translate(c("ASD increased", "ASD decreased", "Other edges")),
      col = c(network$UP_COLOR, network$DOWN_COLOR, network$OTHER_COLOR), lwd = 0.9, bty = "n",
      horiz = TRUE, cex = 0.62, xpd = NA)
    for (i in seq_along(title_indices)) {
      column <- columns[[(i - 1L)%%2L + 1L]]
      pushViewport(viewport(x = unit(mean(column), "npc"), y = unit(mean(title_y[[i]]), "npc"),
        width = unit(diff(column), "npc"), height = unit(diff(title_y[[i]]), "npc")))
      grid.draw(g$grobs[[title_indices[i]]])
      popViewport()
    }
    dev.off()
  }))
}

run <- function(workspace, out, figures = FALSE) {
  summarize_network_score_distribution(workspace, out)
  if (figures)
    plot_network_score_distribution(workspace, out)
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
  thesis_main(forced_analysis = "network_score_distribution", code_dir = code_dir)
}
