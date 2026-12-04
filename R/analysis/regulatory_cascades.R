# Downstream cascades, SFARI annotations and candidate hubs.

summarize_regulatory_cascades <- function(workspace, out) {
  upstream_file <- file.path(dirname(out), "result3", "candidates.csv")
  if (!file.exists(upstream_file)) {
    upstream_file <- file.path(workspace, "结果3_论文表述与研究依据_20261104/附件/candidates.csv")
  }
  suppressPackageStartupMessages({
    library(data.table)
    library(igraph)
  })
  base <- file.path(workspace, "outputs/论文结果_叙事整理_20261027/结果4_候选下游级联与枢纽")
  frozen <- file.path(workspace, "正文结果可视化_汉化版_20261103/结果4_下游级联与候选枢纽/输入")
  summaries <- components <- distributions <- paircounts <- hubs <- displaynodes <- edgetypes <- examples <- sources <- list()
  edge_key <- function(d) {
    unique(d[, .(from = paste(Sender, Ligand, sep = "::"), to = paste(Receiver, Receptor, sep = "::"),
      Layer = "LR")])
  }
  for (region in c("ACC", "PFC")) {
    module <- function(tag) file.path(base, "绘图代码与附件", paste0("结果3_候选通讯级联与调控网络__",
      region, "__", tag), "attachments")
    plot <- readRDS(file.path(module("02_四层级联网络"), "plot_input.rds"))
    provenance <- plot$metadata$source
    provenance$path <- file.path(workspace, sub("^.*?/论文处理/", "", provenance$path, perl = TRUE))
    stopifnot(all(unname(tools::md5sum(provenance$path)) == provenance$md5))
    sourcepath <- provenance$path[provenance$role == "Completed_revised_results"]
    a <- readRDS(sourcepath)
    cs <- as.data.table(a$cascades)
    lr <- as.data.table(a$LR)
    tf <- as.data.table(a$TF)
    td <- as.data.table(a$TF_directed)
    stopifnot(a$config$bootstrap_B == 4999L, a$config$permutation_B == 999L, all(cs$LR_P_value <
      0.05), all(cs$TF_P_value < 0.05), all(abs(cs$P_chain - pmax(cs$LR_P_value, cs$TF_P_value)) <
      1e-12), !anyDuplicated(cs[, .(Sender, Receiver, Ligand, Receptor, TF, Target)]), all(cs$Path_length >=
      1 & cs$Path_length <= 4))
    lidx <- match(cs$LR_ID, lr$LR_ID)
    tidx <- match(cs$TF_ID, tf$TF_ID)
    stopifnot(!anyNA(lidx), !anyNA(tidx), max(abs(cs$LR_Delta - lr$Delta[lidx])) < 1e-12, max(abs(cs$TF_Delta -
      tf$Delta[tidx])) < 1e-12)
    sf <- fread(file.path(module("01_SFARI级联分布"), "SFARI_annotation_used.csv"))
    sf[, Score_used := ifelse(Syndromic %in% c(1, "1", TRUE), "1", as.character(SFARI_score))]
    hit <- rowSums(sapply(c("Ligand", "Receptor", "TF", "Target"), function(role) !is.na(sf$Score_used[match(cs[[role]],
      sf$Gene)])))
    cs[, Current_SFARI_positions := hit]
    dc <- data.table(Region = region, Hits = 0:4, Count = tabulate(hit + 1, 5))
    dc[, Percent_of_all := 100 * Count/sum(Count)]
    dc[, Percent_of_ge2 := ifelse(Hits >= 2, 100 * Count/sum(Count[Hits >= 2]), NA_real_)]
    existing <- fread(file.path(base, "风险基因节点分布/attachments/all_0_to_4_counts.csv"))[Region ==
      region]
    stopifnot(identical(as.integer(dc$Count), as.integer(existing$Count)))
    # Count the four SFARI positions within each directional context.
    pc <- cs[, .(All_candidate_cascades = .N, SFARI_ge2 = sum(Current_SFARI_positions >= 2),
      SFARI_four = sum(Current_SFARI_positions == 4)), by = Macro_Pair]
    previous <- fread(file.path(module("03_通讯对级联计数"), "all_upstream_pairs.csv"))
    setnames(previous, "Communication_pair", "Macro_Pair")
    setkey(previous, Macro_Pair)
    setkey(pc, Macro_Pair)
    stopifnot(isTRUE(all.equal(as.data.frame(pc), as.data.frame(previous), check.attributes = FALSE)))
    pc[, Region := region]
    for (kind in c("LR", "TF")) {
      d <- if (kind == "LR")
        lr else tf
      cmp <- data.table(Region = region, Module = kind, Tests = nrow(d), Raw = sum(d$Raw_P_candidate),
        BH = sum(d$FDR_BH), BY = sum(d$FDR_BY), Minimum_BH = min(d$BH_q), Inference_scale = unique(d$Inference_scale))
      components[[paste(region, kind)]] <- cmp
      if (kind == "LR")
        stopifnot(max(abs(d$Control_weight - sqrt(d$Control_ligand_mean * d$Control_receptor_mean))) <
          1e-12, max(abs(d$ASD_weight - sqrt(d$ASD_ligand_mean * d$ASD_receptor_mean))) <
          1e-12, max(abs(d$Inference_delta - log(d$ASD_weight/d$Control_weight))) < 1e-12) else stopifnot(max(abs(d$Delta - (d$ASD_weight - d$Control_weight))) < 1e-12)
    }
    n <- as.data.table(plot$nodes)
    e <- as.data.table(plot$edges)
    g <- igraph::graph_from_data_frame(e, directed = TRUE, vertices = n)
    stopifnot(all(igraph::degree(g, mode = "all")[n$name] == n$Degree))
    core <- cs[Current_SFARI_positions == 4]
    wanted_nodes <- unique(rbindlist(lapply(c("Ligand", "Receptor", "TF", "Target"), function(role) {
      data.table(name = paste(role, if (role == "Ligand")
        core$Sender else core$Receiver, core[[role]], sep = "::"))
    })))$name
    stopifnot(setequal(n$name, wanted_nodes))
    for (type in c("LR", "TF-target association")) {
      links <- if (type == "LR")
        unique(core[, .(from = paste("Ligand", Sender, Ligand, sep = "::"), to = paste("Receptor",
          Receiver, Receptor, sep = "::"))]) else unique(core[, .(from = paste("TF", Receiver, TF, sep = "::"), to = paste("Target",
        Receiver, Target, sep = "::"))])
      actual <- e[Edge_type == type, .(from, to)]
      stopifnot(setequal(paste(links$from, links$to), paste(actual$from, actual$to)))
    }
    counts <- e[, .N, by = .(Edge_type, Evidence)]
    counts[, Region := region]
    edgetypes[[region]] <- counts
    n[, Region := region]
    displaynodes[[region]] <- n[order(-Degree)]
    # Deduplicate molecular relations before counting hub degree.
    changed <- unique(rbind(edge_key(cs), unique(cs[, .(from = paste(Receiver, pmin(TF, Target),
      sep = "::"), to = paste(Receiver, pmax(TF, Target), sep = "::"), Layer = "TF-target")])))
    background <- unique(rbind(edge_key(lr[is.finite(P_value)]), unique(td[is.finite(P_value),
      .(from = paste(Receiver, pmin(TF, Target), sep = "::"), to = paste(Receiver, pmax(TF,
        Target), sep = "::"), Layer = "TF-target")])))
    deg <- function(z) rbind(z[, .(Node = from)], z[, .(Node = to)])[, .(N = .N), by = Node]
    cd <- deg(changed)
    bd <- deg(background)
    hh <- fread(file.path(module("04_候选枢纽基因"), "all_hub_candidates.csv"))
    m <- match(hh$Node, cd$Node)
    v <- cd$N[m]
    v[is.na(v)] <- 0
    stopifnot(all(hh$Changed_degree == v), all(hh$Eligible_degree == bd$N[match(hh$Node, bd$Node)]),
      max(abs(hh$Changed_fraction - hh$Changed_degree/hh$Eligible_degree)) < 1e-12)
    hh[, Region := region]
    hubs[[region]] <- hh
    frozen_network <- as.data.table(readRDS(file.path(frozen, paste0("02_", region, "_四层级联网络.rds")))$data)
    stopifnot(setequal(frozen_network$name, n$name), all(frozen_network$Degree == n$Degree[match(frozen_network$name,
      n$name)]))
    frozen_hub <- as.data.table(readRDS(file.path(frozen, paste0("03_", region, "_候选枢纽基因.rds")))$data)
    stopifnot(all(frozen_hub$Changed_degree == hh$Changed_degree[match(frozen_hub$Node, hh$Node)]))
    upstream <- as.data.frame(fread(upstream_file))
    upstream <- upstream[upstream$region == region, ]
    stopifnot(setequal(upstream$communication_pair, pc$Macro_Pair))
    summaries[[region]] <- data.table(Region = region, Communication_pairs = nrow(pc), Directional_contexts = uniqueN(cs$Context_ID),
      Cascades = nrow(cs), SFARI_ge2 = sum(hit >= 2), SFARI_four = sum(hit == 4), Unique_LR = uniqueN(cs$LR_ID),
      Unique_TF = uniqueN(cs$TF_ID), Core_nodes = nrow(n), Core_edges = nrow(e), BH_cascades = sum(cs$Chain_BH_q <
        0.05), BY_cascades = sum(cs$Chain_BY_q < 0.05), Both_stable = sum(cs$Both_stable),
      All_reference_flags = sum(cs$All_reference_flags))
    ex <- core[(TF == "YY1" & Ligand == "NLGN3") | (TF == "MEF2C" & Ligand == "NLGN3") | (Receptor ==
      "PTPRS" & TF == "MEF2C")]
    if (!nrow(ex))
      ex <- head(core, 10)
    ex <- ex[order(LR_P_value, TF_P_value)]
    examples[[region]] <- ex[, .(Region = region, Macro_Pair, Sender, Receiver, Ligand, Receptor,
      TF, Target, LR_Control_weight, LR_ASD_weight, LR_Delta, LR_P_value, TF_Control_weight,
      TF_ASD_weight, TF_Delta, TF_P_value, Path, Path_length)]
    distributions[[region]] <- dc
    paircounts[[region]] <- pc
    sources[[region]] <- cbind(Region = region, provenance)
  }
  for (key in c("summaries", "components", "distributions", "paircounts", "hubs", "displaynodes",
    "edgetypes", "examples", "sources")) fwrite(rbindlist(get(key), fill = TRUE), file.path(out,
    paste0(key, ".csv")))
  actual <- rbindlist(distributions)[Hits >= 2]
  fg <- as.data.table(readRDS(file.path(frozen, "01_级联中的风险基因节点分布.rds"))$data)
  setkey(actual, Region, Hits)
  setkey(fg, Region, Hits)
  stopifnot(all(actual$Count == fg$Count), max(abs(actual$Percent_of_ge2 - fg$Percentage)) < 1e-10)
  jsonlite::write_json(list(source_hashes_match = TRUE, component_scores_match = TRUE, chain_p_is_component_max = TRUE,
    candidate_counts_match = TRUE, SFARI_position_counts_match = TRUE, core_graph_matches_candidate_subset = TRUE,
    unique_relationship_hubs_recomputed = TRUE, analysis_recomputed = FALSE), file.path(out,
    "verification.json"), pretty = TRUE, auto_unbox = TRUE)
  print(rbindlist(summaries))
  print(rbindlist(components))
  print(rbindlist(distributions))
  print(head(rbindlist(examples), 6))
}

plot_regulatory_cascades <- function(workspace, out) {
  draw_result(workspace, out, 4L, quote({
    # Preserve the original size of the network nodes after placement.
    SCALE <- 3
    risk <- get_input(4, "01_级联中的风险基因节点分布") + ggplot2::labs(x = "SFARI-annotated positions per cascade")
    single(4, "sfari_node_distribution", 15, 4.2, risk)
    for (r in c("ACC", "PFC")) {
      n <- paste0("02_", r, "_四层级联网络")
      p <- get_input(4, n)
      for (i in seq_along(p$layers)) {
        layer <- p$layers[[i]]
        if (inherits(layer$geom, "GeomRichText")) {
          gene_pt <- 3.95
          cell_pt <- 3.35
          layer$aes_params$size <- gene_pt * SCALE/ggplot2::.pt
          layer$aes_params$family <- FONT
          d <- layer$data
          cell_text <- d$Cell_type
          layer$data$Label_html <- gsub("font-size:9.5pt", sprintf("font-size:%.2fpt", cell_pt *
          SCALE), d$Label_html, fixed = TRUE)
          # Measure text on the Cairo device before placing labels.
          bounds <- range(d$x_plot) + c(-1.1, 1.1)
          range_x <- diff(bounds)
          canvas_cm <- 12.3
          pdf <- tempfile(fileext = ".pdf")
          cairo_pdf(pdf, family = FONT, width = 6, height = 3)
          label_width <- function(s, pt, face) {
          vapply(s, function(z) convertWidth(grobWidth(textGrob(z, gp = gpar(fontfamily = FONT,
            fontsize = pt * SCALE, fontface = face))), "cm", valueOnly = TRUE)/SCALE,
            0)
          }
          span <- (pmax(label_width(d$Gene, gene_pt, "bold"), label_width(cell_text, cell_pt,
          "plain")) * 1.15 + 0.08) * range_x/canvas_cm
          dev.off()
          unlink(pdf)
          label_x <- pmax(bounds[1] + span/2, pmin(bounds[2] - span/2, d$x_plot))
          for (indices in split(seq_len(nrow(d)), list(d$Layer, d$label_side), drop = TRUE)) {
          idx <- indices[order(d$x_plot[indices])]
          if (sum(span[idx]) > range_x) stop(r, ": label row requires ", sum(span[idx]) *
            canvas_cm/range_x, " cm")
          cursor <- bounds[1]
          for (j in idx) {
            label_x[j] <- max(label_x[j], cursor + span[j]/2)
            cursor <- label_x[j] + span[j]/2
          }
          cursor <- bounds[2]
          for (j in rev(idx)) {
            label_x[j] <- min(label_x[j], cursor - span[j]/2)
            cursor <- label_x[j] - span[j]/2
          }
          stopifnot(cursor >= bounds[1] - 1e-08)
          }
          layer$data$label_x <- label_x
          layer$data$label_y <- round(d$y_plot) + d$label_side * 0.274
          layer$data$label_vjust <- 0.5
          layer$aes_params$lineheight <- 0.88
          layer$mapping$x <- rlang::quo(label_x)
          leaders <- layer$data[abs(label_x - d$x_plot) > 0.14, ]
          if (nrow(leaders)) {
          guide <- geom_segment(data = leaders, aes(x = x_plot, xend = label_x, y = y_plot,
            yend = label_y), inherit.aes = FALSE, colour = "#B1B9BF", linewidth = 0.32,
            show.legend = FALSE)
          p$layers <- append(p$layers, list(guide), after = i - 1)
          }
          break
        }
      }
      network_y <- p$scales$get_scales("y")
      network_y$limits <- c(0.4, 4.6)
      p <- p + labs(x = NULL, y = NULL) + theme(axis.text.x = element_blank(), axis.title = element_blank(),
        plot.title = element_text(margin = margin(b = 9)), legend.box = "vertical", legend.margin = margin(0,
          2, 0, 2), legend.key.width = unit(2 * SCALE, "mm"))
      single(4, paste0(r, "_four_layer_network"), 15, 8.3, p + theme(legend.position = if (r ==
        "ACC") "none" else "bottom"), TRUE)
      single(4, paste0(r, "_four_layer_network_with_legend"), 15, 9.2, p, TRUE)
      for (stub in c("03_%s_候选枢纽基因", "04_%s_候选通讯对级联数量")) {
        n <- sprintf(stub, r)
        single(4, paste0(r, "_", if (startsWith(stub, "03")) "candidate_hubs" else "cascades_by_pair"),
          15, 10, get_input(4, n))
      }
    }
  }))
}

run <- function(workspace, out, figures = FALSE) {
  summarize_regulatory_cascades(workspace, out)
  if (figures)
    plot_regulatory_cascades(workspace, out)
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
  thesis_main(forced_analysis = "regulatory_cascades", code_dir = code_dir)
}
