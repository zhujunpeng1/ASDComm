# Comparison of ASDComm with six other methods.

# Calculate AP at distinct score thresholds and give tied AUROC comparisons half credit.
localization_metrics <- function(scores, targets) {
  stopifnot(length(scores) == 17L, all(is.finite(scores)), !anyNA(targets), sum(targets) ==
    4L)
  pair_differences <- outer(scores[targets], scores[!targets], "-")
  auc <- mean((pair_differences > 0) + 0.5 * (pair_differences == 0))
  thresholds <- sort(unique(scores), decreasing = TRUE)
  true_positives <- vapply(thresholds, function(x) sum(targets & scores >= x), integer(1))
  retrieved <- vapply(thresholds, function(x) sum(scores >= x), integer(1))
  ap <- sum(diff(c(0, true_positives))/sum(targets) * true_positives/retrieved)
  c(AP = ap, AUROC = auc)
}

summarize_method_comparison <- function(workspace, out) {
  inputs <- file.path(workspace, "正文结果可视化_汉化版_20261103", "结果5_方法比较",
    "输入")
  write_table <- function(x, name) {
    write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  }

  # Overlap of the 50 highest-scoring pairs in each region.
  top <- readRDS(file.path(inputs, "upset_full_precision.rds"))
  write_table(top$overlaps, "top50_pairwise_overlap")
  shared <- lapply(c("ACC", "PFC"), function(region) {
    sets <- top$sets[[paste0("ASD_", region)]]
    stopifnot(length(sets) == 7L, all(lengths(sets) == 50L))
    data.frame(region = region, shared_by_all = length(Reduce(intersect, sets)), ASDComm_only = length(setdiff(sets$ASDComm,
      Reduce(union, sets[names(sets) != "ASDComm"]))))
  })
  write_table(do.call(rbind, shared), "overlap_summary")

  final <- file.path(workspace, "结果5_方法比较定稿_20261102")
  readouts <- read.csv(file.path(final, "inputs", "network_node_readouts.csv"))
  network <- subset(readouts, contrast == "paired")
  baseline_file <- file.path(workspace, "模拟接收类型识别_方法对比_20261102", "attachments",
    "receptor_baseline_readouts.csv")
  baseline <- subset(read.csv(baseline_file), contrast == "paired")
  baseline$method <- "Receptor expression"
  baseline$total_rewiring <- baseline$receptor_mean_change
  variables <- c("region", "seed", "method", "total_rewiring", "receiver_program_modified")
  combined <- rbind(network[variables], baseline[variables])
  groups <- split(combined, combined[c("region", "seed", "method")], drop = TRUE)
  by_seed <- do.call(rbind, lapply(groups, function(group) {
    values <- localization_metrics(group$total_rewiring, tolower(group$receiver_program_modified) ==
      "true")
    cbind(group[1, c("region", "seed", "method")], as.data.frame(as.list(values)))
  }))
  stopifnot(nrow(by_seed) == 128L, all(table(by_seed$region, by_seed$method) == 8L))
  cached <- subset(read.csv(file.path(dirname(inputs), "附件", "metrics_by_simulation.csv")),
    contrast == "paired")
  key <- function(x) paste(x$region, x$seed, x$method)
  cached <- cached[match(key(by_seed), key(cached)), ]
  stopifnot(max(abs(by_seed$AP - cached$AP)) < 1e-12, max(abs(by_seed$AUROC - cached$AUROC)) <
    1e-12)
  write_table(by_seed, "localization_by_replicate")
  metrics <- aggregate(cbind(AP, AUROC) ~ region + method, by_seed, mean)
  write_table(metrics, "target_cell_type_localization")

  # The two Mecp2 SIC references use the same candidate pairs and direction.
  dir_plot <- readRDS(file.path(inputs, "03_候选通讯变化与实验方向的一致性.rds"))
  direction <- dir_plot[[1]]$data
  agreement <- dir_plot[[2]][[1]]$data
  stopifnot(nrow(direction) == 19L * 7L, nrow(agreement) == 4L * 7L)
  counts <- lapply(c("R04", "R05"), function(id) {
    rows <- agreement[agreement$readout_id == id, ]
    unname(as.matrix(rows[order(rows$method), c("same_sign", "case_count")]))
  })
  stopifnot(identical(counts[[1]], counts[[2]]))
  write_table(direction, "candidate_score_directions")
  write_table(agreement[agreement$readout_id %in% c("R01", "R04", "R03"), ], "experimental_direction_agreement")
  print(subset(metrics, method == "ASDComm"))
}

plot_method_comparison <- function(workspace, out) {
  draw_result(workspace, out, 5L, quote({
    simulation <- local({
      out <- file.path(ROOT, "结果5_方法比较")
      suppressPackageStartupMessages({
        library(ggplot2)
        library(dplyr)
      })
      d <- read.csv(file.path(out, "附件", "metrics_by_simulation.csv"), check.names = FALSE) |>
        filter(contrast == "paired")
      methods <- c("ASDComm", "LogFC", "NATMI", "SCA", "Connectome", "iTALK", "CellChat",
        "Receptor expression")
      stopifnot(nrow(d) == 128L, all(table(d$region, d$method) == 8L))
      long <- bind_rows(mutate(d, metric = "AUROC", value = AUROC), mutate(d, metric = "AP",
        value = AP)) |>
        mutate(metric = factor(metric, c("AUROC", "AP")), region = factor(region, c("ACC",
          "PFC")), ypos = match(method, rev(methods)), region_offset = ifelse(region ==
          "ACC", 0.16, -0.16), seed_offset = seq(-0.055, 0.055, length.out = 8)[match(seed,
          sort(unique(seed)))])
      z <- long |>
        group_by(metric, method, region, ypos, region_offset) |>
        summarise(value = mean(value), .groups = "drop")
      labels <- parse(text = vapply(rev(methods), function(m) {
        if (m == "ASDComm") "bold(ASDComm)" else sprintf("plain(\"%s\")", m)
      }, character(1)))
      zero_guide <- data.frame(metric = factor("AUROC", c("AUROC", "AP")))
      row_guide <- data.frame(ypos = 1:8)
      p <- ggplot(long, aes(colour = region)) + geom_segment(data = row_guide, aes(x = 0,
        xend = 1, y = ypos, yend = ypos), inherit.aes = FALSE, linewidth = 0.38, colour = "#F0F2F2") +
        geom_hline(yintercept = 1.5, linewidth = 0.45, colour = "#C8D0CE") + geom_vline(data = zero_guide,
        aes(xintercept = 0.5), linewidth = 0.4, linetype = "dashed", colour = "#AFB9B5") +
        geom_point(aes(x = value, y = ypos + region_offset + seed_offset), size = 1.65,
          alpha = 0.34, show.legend = FALSE) + geom_point(data = z, aes(x = value, y = ypos +
        region_offset), shape = 18, size = 3.3) + geom_text(data = z, aes(x = 1.075, y = ypos +
        region_offset, label = sprintf("%.3f", value)), size = 3.5, show.legend = FALSE) +
        facet_grid(. ~ metric) + scale_colour_manual(values = c(ACC = "#5145CD", PFC = "#559A7A")) +
        scale_y_continuous(breaks = 1:8, labels = labels, limits = c(0.6, 8.4), expand = c(0,
          0)) + scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), limits = c(-0.015,
        1.14), expand = c(0, 0)) + guides(colour = guide_legend(override.aes = list(shape = 18,
        size = 3.5, alpha = 1))) + labs(x = NULL, y = NULL, colour = NULL) + theme_classic(base_family = FONT,
        base_size = 12) + theme(plot.margin = margin(10, 16, 6, 8), axis.text = element_text(colour = "#29343A"),
        axis.text.y = element_text(size = 11.5, margin = margin(r = 8)), axis.text.x = element_text(size = 11),
        axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.line.x = element_line(linewidth = 0.4,
          colour = "#55635D"), axis.ticks.x = element_line(linewidth = 0.4, colour = "#55635D"),
        strip.background = element_blank(), strip.text = element_text(face = "bold", size = 15),
        panel.spacing.x = grid::unit(1.25, "lines"), legend.position = "bottom", legend.text = element_text(size = 12),
        legend.margin = margin(t = 6), legend.key.width = grid::unit(0.45, "in"))
      environment()
    })
    SCALE <- 1
    sim <- simulation$p + scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(-0.015, 1.42),
      expand = c(0, 0)) + scale_y_continuous(breaks = 1:8, labels = rev(simulation$methods),
      limits = c(0.6, 8.4), expand = c(0, 0)) + guides(colour = guide_legend(override.aes = list(shape = 18,
      size = 2.2, alpha = 1)))
    sim$layers[[4]]$aes_params$size <- 0.75
    sim$layers[[5]]$aes_params$size <- 1.4
    sim$layers[[6]]$mapping$x <- rlang::new_quosure(1.24, rlang::empty_env())
    single(5, "target_cell_type_localization", 8.54, 6.68, sim)
    SCALE <- 3
    dir_plot <- get_input(5, "03_候选通讯变化与实验方向的一致性")
    direction <- dir_plot[[1]]$data
    agreement <- dir_plot[[2]][[1]]$data
    stopifnot(nrow(direction) == 19L * 7L, nrow(agreement) == 4L * 7L)
    # Combine R04 and R05 because both use the same pairs and SIC direction.
    sic_counts <- lapply(c("R04", "R05"), function(id) {
      d <- agreement[agreement$readout_id == id, ]
      unname(as.matrix(d[order(d$method), c("same_sign", "case_count")]))
    })
    stopifnot(identical(sic_counts[[1]], sic_counts[[2]]))
    readout_order <- c("R01", "R04", "R03")
    agreement <- agreement[agreement$readout_id %in% readout_order, ]
    plot_pdf(5, "score_directions_and_experimental_agreement", 15, 8.34, function() {
      grid.newpage()
      label <- function(s, x, y, size = 6, just = "centre", ...) grid.text(s, cm(x), cm(y +
        0.24), just = just, gp = gpar(fontfamily = FONT, fontsize = size * SCALE, ...))
      rect <- function(x, y, w, h, col) grid.rect(cm(x), cm(y + 0.24), cm(w), cm(h), gp = gpar(fill = col,
        col = NA))
      # Narrow the score matrix while keeping the candidate labels at full size.
      label("ASD–control score differences", 4.5, 7.84, 8.5, fontface = "bold")
      label("Agreement with mouse recordings", 12.22, 7.84, 8.5, fontface = "bold")
      methods <- levels(direction$method)
      case_rows <- unique(direction[order(direction$candidate_order), c("case_label", "evidence_group")])
      gaps <- c(0, cumsum(case_rows$evidence_group[-1] != head(case_rows$evidence_group, -1)))
      ys <- 6.64 - (seq_len(nrow(case_rows)) - 1) * 0.285 - gaps * 0.32
      xs <- seq(3.95, 8.48, length.out = 7)
      direction_tile_width <- 0.72
      label(methods, xs, rep(c(7.43, 7.17), length.out = 7), 5.25)
      label("Cell-type pair", 3.5, 7.17, 5.7, just = "right")
      group_start <- which(!duplicated(case_rows$evidence_group))
      group_labels <- c("Specific experimental readouts (5)", "Indirect functional evidence (2)",
        "Inhibitory input: mixed findings (3)", "No directional reference (9)")
      stopifnot(length(group_start) == length(group_labels))
      label(group_labels, 0.26, ys[group_start] + 0.28, 5.6, just = "left", col = "#43665E")
      grid.segments(cm(xs[1]), cm(ys[group_start] + 0.52), cm(tail(xs, 1) + direction_tile_width/2),
        cm(ys[group_start] + 0.52), gp = gpar(col = "#D5E0DC", lwd = 0.45 * SCALE))
      label(gsub("<=>", "↔", case_rows$case_label, fixed = TRUE), 3.5, ys, 5.05, just = "right")
      row <- match(direction$case_label, case_rows$case_label)
      col <- match(direction$method, methods)
      arrow_cols <- c(`Higher score` = "#D43F31", `Lower score` = "#5145CD", `No numerical change` = "#87939B")
      tile_cols <- c(`Higher score` = "#F9E5E1", `Lower score` = "#E8E4F8", `No numerical change` = "#EDF0F2")
      rect(xs[col], ys[row], direction_tile_width, 0.248, tile_cols[as.character(direction$score_direction)])
      label(direction$arrow, xs[col], ys[row], 6.4, col = arrow_cols[as.character(direction$score_direction)])
      direction_legend_x <- c(3.99, 6.74)
      direction_legend_y <- 0.17
      rect(direction_legend_x, direction_legend_y, 0.18, 0.16, unname(tile_cols[1:2]))
      label(c("↑ Higher in ASD", "↓ Lower in ASD"), direction_legend_x + 0.16, direction_legend_y,
        6, just = "left")
      right_x <- c(11.4, 12.75, 14.1)
      right_y <- 5.95 - (seq_along(methods) - 1) * 0.65
      label("Same direction / total", 12.22, 7.4, 5.9)
      headings <- c("VIP cell sEPSC\namplitude\nincreased", "Higher SIC\nfrequency in\nneurons",
        "Loss of astrocyte\nfacilitation of\nsynaptic events")
      label(headings, right_x, 7.07, 5.1, just = c("centre", "top"), lineheight = 1.05)
      label(methods, 10.66, right_y, 5.25, just = "right")
      fraction <- agreement$same_sign/agreement$case_count
      shades <- colorRampPalette(c("#F2F7F5", "#238B82"))(101)
      xr <- right_x[match(agreement$readout_id, readout_order)]
      yr <- right_y[match(agreement$method, methods)]
      rect(xr, yr, 1.28, 0.53, shades[1L + round(100 * fraction)])
      label(paste0(agreement$same_sign, "/", agreement$case_count), xr, yr, 6.4, col = ifelse(fraction >=
        0.75, "white", "#233746"), fontface = "bold")
    })

    # Recompute exact intersections and check them against the saved table.
    upset <- list(x = get_input(5, "upset_full_precision"))
    SCALE <- 1
    draw_upset <- function(r) {
      comb <- ComplexHeatmap::make_comb_mat(upset$x$sets[[paste0("ASD_", r)]])
      methods <- ComplexHeatmap::set_name(comb)
      k <- match("ASDComm", methods)
      comb <- comb[substr(ComplexHeatmap::comb_name(comb), k, k) == "1" | ComplexHeatmap::comb_degree(comb) ==
        1]
      ref <- read.csv(file.path(ROOT, sections[5], "附件", paste0("ASD_", r, "_交集数量.csv")),
        colClasses = c("character", "integer"), check.names = FALSE)
      stopifnot(identical(ComplexHeatmap::comb_name(comb), ref[[1]]), identical(as.integer(ComplexHeatmap::comb_size(comb)),
        ref[[2]]))
      comb <- comb[order(ComplexHeatmap::comb_size(comb), decreasing = TRUE)]
      counts <- ComplexHeatmap::comb_size(comb)
      totals <- ComplexHeatmap::set_size(comb)
      stopifnot(all(totals == 50L), max(counts) <= 20L)
      x <- seq(1.56, 5.16, length.out = length(counts))
      y <- seq(1.34, 0.22, length.out = length(methods))
      gp <- function(size, ...) gpar(fontsize = size, fontfamily = FONT, ...)
      txt <- function(s, a, b, size, just = "centre", ...) grid.text(s, cm(a), cm(b), just = just,
        gp = gp(size, ...))
      rect <- function(a, b, w, h, fill) grid.rect(cm(a), cm(b), width = cm(w), height = cm(h),
        gp = gpar(fill = fill, col = NA))
      txt(r, 3.1, 3.04, 8.5, fontface = "bold")
      txt("Intersection\nsize", 0.49, 2.09, 5.6)
      baseline <- 1.54
      ceiling <- 2.65
      ticks <- seq(0, 20, 5)
      tick_y <- baseline + ticks/20 * (ceiling - baseline)
      grid.lines(cm(c(1.43, 1.43)), cm(c(baseline, ceiling)), gp = gpar(col = "#404040", lwd = 0.65))
      grid.segments(cm(1.39), cm(tick_y), cm(1.43), cm(tick_y), gp = gpar(col = "#404040",
        lwd = 0.55))
      txt(ticks, 1.34, tick_y, 4.9, just = "right")
      heights <- (ceiling - baseline) * counts/20
      rect(x, baseline + heights/2, 0.135, heights, "#69B3A2")
      txt(counts, x, baseline + heights + 0.074, 5)
      rect(3.38, y, 3.88, 0.174, ifelse(methods == "ASDComm", "#E8F5E9", rep(c("#F0F0F0",
        "white"), length.out = length(y))))
      txt(methods, 1.36, y, 4.8, just = "right", col = ifelse(methods == "ASDComm", "#25897D",
        "black"))
      for (j in seq_along(x)) {
        hits <- strsplit(ComplexHeatmap::comb_name(comb)[j], "")[[1]] == "1"
        grid.circle(cm(rep(x[j], length(y))), cm(y), r = unit(0.235, "mm"), gp = gpar(col = NA,
          fill = "#C8C8C8"))
        if (sum(hits) > 1L) grid.lines(cm(rep(x[j], 2)), cm(range(y[hits])), gp = gpar(col = "#181818",
          lwd = 0.68))
        grid.circle(cm(rep(x[j], sum(hits))), cm(y[hits]), r = unit(0.33, "mm"), gp = gpar(col = NA,
          fill = "#181818"))
      }
      txt("Set size", 5.75, 1.63, 5.35)
      widths <- 0.48 * totals/50
      rect(5.38 + widths/2, y, widths, 0.088, "#303030")
      txt(totals, 6.09, y, 4.95, just = "right")
    }
    for (r in c("ACC", "PFC")) {
      plot_pdf(5, paste0(r, "_top50_upset"), 6.2, 3.28, function() {
        grid.newpage()
        draw_upset(r)
      })
    }
  }))
}

run <- function(workspace, out, figures = FALSE) {
  summarize_method_comparison(workspace, out)
  if (figures)
    plot_method_comparison(workspace, out)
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
  thesis_main(forced_analysis = "method_comparison", code_dir = code_dir)
}
