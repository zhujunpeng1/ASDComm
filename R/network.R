# ASDComm inference for a single pooled expression data set.

# Count shared GRN links relative to the smaller of the two edge sets.
compute_grn_similarity <- function(net, directed = FALSE) {
  m <- length(unique(net[, ncol(net)]))
  n <- ncol(net)
  Sim <- matrix(NA, m, m)

  for (i in 1:(m - 1)) {
    for (j in (i + 1):m) {
      net1 <- net[which(net[, n] %in% i), 1:2]
      net2 <- net[which(net[, n] %in% j), 1:2]
      net1_graph_interin <- make_graph(c(t(net1)), directed = directed)
      net2_graph_interin <- make_graph(c(t(net2)), directed = directed)
      overlap_interin <- nrow(igraph::as_data_frame(net1_graph_interin %s% net2_graph_interin))
      Sim[i, j] <- overlap_interin/min(nrow(net1), nrow(net2))
      Sim[j, i] <- Sim[i, j]
    }
  }
  diag(Sim) <- 1
  return(Sim)
}

# Use genes as rows and nuclei as columns within each cell type.
expression_blocks <- function(meta_df, expr_mat, cell_types) {
  blocks <- list()
  for (ct in cell_types) {
    cells <- meta_df$cell[meta_df$cluster == ct]
    blocks[[ct]] <- expr_mat[, cells, drop = FALSE]
  }
  return(blocks)
}

# Fill absent correlations with the same seeded noise in each fit.
estimate_gene_network <- function(x, all_genes) {
  sd_vals <- apply(x, 1, sd, na.rm = TRUE)
  keep_genes <- rownames(x)[!is.na(sd_vals) & sd_vals > 0]
  keep_genes <- keep_genes[keep_genes %in% all_genes]

  x_active <- x[keep_genes, , drop = FALSE]

  set.seed(12345)
  cor_full <- matrix(rnorm(length(all_genes)^2, mean = 0, sd = 1e-06), nrow = length(all_genes),
    ncol = length(all_genes), dimnames = list(all_genes, all_genes))
  diag(cor_full) <- 1

  if (length(keep_genes) > 1) {
    cor_active <- suppressWarnings(cor(t(x_active), method = "spearman"))

    set.seed(12345)
    cor_active[is.na(cor_active)] <- rnorm(sum(is.na(cor_active)), mean = 0, sd = 1e-06)

    cor_full[keep_genes, keep_genes] <- cor_active
  } else if (length(keep_genes) == 1) {
    cor_full[keep_genes, keep_genes] <- 1
  }
  return(cor_full)
}

# Estimate one RGCCA component per cell type and correlate the component scores.
compute_expression_correlation <- function(meta_data, sc_expr, cell_types) {
  n_types <- length(cell_types)
  expr_blocks <- expression_blocks(meta_data, sc_expr, cell_types)

  design <- matrix(1, n_types, n_types)
  diag(design) <- 0
  colnames(design) <- rownames(design) <- cell_types

  # RGCCA uses the centroid scheme and one component per unscaled block.
  gcca_result <- rgcca(blocks = expr_blocks, connection = design, scale = FALSE, scheme = "centroid",
    ncomp = rep(1, n_types))

  comp_mat <- sapply(gcca_result$Y, function(x) x[, 1])
  cor_matrix <- cor(comp_mat)
  diag(cor_matrix) <- 1
  rownames(cor_matrix) <- colnames(cor_matrix) <- cell_types
  cor_matrix <- pmax(cor_matrix, 0)
  cor_matrix
}

build_network <- function(TARGET_DATASET, expression_root, LR_DB_FILE, output_root) {
  META_FILE <- file.path(expression_root, "meta.tsv")
  set.seed(123L)
  dataset_meta_info <- list(ASD_all = list(diagnosis = "ASD", region = NA), Control_all = list(diagnosis = "Control",
    region = NA), ASD_ACC = list(diagnosis = "ASD", region = "ACC"), ASD_PFC = list(diagnosis = "ASD",
    region = "PFC"), Control_ACC = list(diagnosis = "Control", region = "ACC"), Control_PFC = list(diagnosis = "Control",
    region = "PFC"))

  if (!TARGET_DATASET %in% names(dataset_meta_info)) {
    stop("Invalid dataset name.")
  }

  EXPECTED_DIAGNOSIS <- dataset_meta_info[[TARGET_DATASET]]$diagnosis
  EXPECTED_REGION <- dataset_meta_info[[TARGET_DATASET]]$region

  suppressPackageStartupMessages({
    library(data.table)
    library(R.utils)
    library(tidyverse)
    library(dorothea)
    library(RGCCA)
    library(igraph)
  })

  master_meta <- fread(META_FILE, sep = "\t", colClasses = "character")
  required_meta_cols <- c("cell", "cluster", "diagnosis", "region")
  if (!all(required_meta_cols %in% names(master_meta))) {
    stop("meta.tsv must contain cell, cluster, diagnosis and region.")
  }
  if (anyNA(master_meta$cell) || any(!nzchar(master_meta$cell)) || anyDuplicated(master_meta$cell)) {
    stop("Cell identifiers in meta.tsv must be nonempty and unique.")
  }
  if (!file.exists(LR_DB_FILE))
    stop("Ligand–receptor database not found.")

  OUTPUT_DIR <- file.path(output_root, "reconstructed_networks")
  if (!dir.exists(OUTPUT_DIR))
    dir.create(OUTPUT_DIR, recursive = TRUE)

  EXPR_FILE <- file.path(expression_root, paste0(TARGET_DATASET, ".tsv"))
  if (!file.exists(EXPR_FILE))
    EXPR_FILE <- paste0(EXPR_FILE, ".gz")
  if (!file.exists(EXPR_FILE))
    stop("Expression .tsv or .tsv.gz file not found.")

  OUTPUT_FILE <- file.path(OUTPUT_DIR, paste0(TARGET_DATASET, "_Output_Matrices.RData"))
  if (file.exists(OUTPUT_FILE))
    stop("Output already exists. Set a new ASD_OUTPUT_DIR: ", OUTPUT_FILE)



  message("Building ", TARGET_DATASET, " from ", EXPR_FILE)

  # gene_ID can contain a prefix separated from the gene symbol by a pipe.
  raw_expr_data <- fread(EXPR_FILE, sep = "\t", header = TRUE, check.names = FALSE)
  if (anyDuplicated(names(raw_expr_data)))
    stop("The expression matrix has duplicated column names.")
  if ("gene_ID" %in% names(raw_expr_data)) {
    if ("gene" %in% names(raw_expr_data))
      stop("Both gene_ID and gene are present. Check the gene identifier column.")
    raw_expr_data[, gene := sub("^.*\\|", "", as.character(gene_ID))]
    raw_expr_data[, gene_ID := NULL]
  } else if (!"gene" %in% names(raw_expr_data)) {
    stop("The expression matrix lacks gene_ID or gene.")
  }
  expression_columns <- setdiff(names(raw_expr_data), "gene")
  if (anyNA(raw_expr_data$gene) || any(!nzchar(raw_expr_data$gene)))
    stop("Empty gene identifiers found.")
  if (!all(vapply(raw_expr_data[, ..expression_columns], is.numeric, logical(1)))) {
    stop("Expression columns must be numeric.")
  }

  idx <- match(expression_columns, master_meta$cell)
  if (anyNA(idx))
    stop("Some expression columns do not have matching cells in meta.tsv.")
  matched_meta <- master_meta[idx]
  if (anyNA(matched_meta$diagnosis) || any(matched_meta$diagnosis != EXPECTED_DIAGNOSIS)) {
    stop("Some cells do not belong to the selected diagnosis group.")
  }
  if (!is.na(EXPECTED_REGION) && (anyNA(matched_meta$region) || any(matched_meta$region != EXPECTED_REGION))) {
    stop("Some cells do not belong to the selected region.")
  }
  if (anyNA(matched_meta$cluster) || any(!nzchar(matched_meta$cluster)))
    stop("Missing cell type labels found.")

  # Average duplicate gene rows before filtering on variance.
  agg_expr_data <- raw_expr_data[, lapply(.SD, mean, na.rm = TRUE), by = gene, .SDcols = expression_columns]
  rm(raw_expr_data)
  gc()
  agg_expr_matrix <- as.data.frame(agg_expr_data)
  rownames(agg_expr_matrix) <- agg_expr_matrix$gene
  agg_expr_matrix <- agg_expr_matrix[, -1, drop = FALSE]
  rm(agg_expr_data)
  gc()

  if (any(!is.finite(as.matrix(agg_expr_matrix))))
    stop("The aggregated expression matrix contains nonfinite values.")
  gene_sd <- apply(agg_expr_matrix, 1, sd)
  normalized_expr <- agg_expr_matrix[gene_sd > 0, , drop = FALSE]
  rm(agg_expr_matrix, gene_sd)
  gc()

  # The last two prior-table columns contain the ligand and receptor entries.
  lr_genes_df <- read.csv(LR_DB_FILE, stringsAsFactors = FALSE) %>%
    select(ligand = ncol(.) - 1, receptor = ncol(.)) %>%
    mutate(across(everything(), ~str_split(as.character(.x), "[,+]"))) %>%
    rowwise() %>%
    mutate(pair = list(expand.grid(ligand = ligand, receptor = receptor, stringsAsFactors = FALSE))) %>%
    ungroup() %>%
    select(pair) %>%
    unnest(pair) %>%
    mutate(across(everything(), str_trim)) %>%
    filter(ligand != "", receptor != "") %>%
    drop_na()

  lr_genes <- unique(c(lr_genes_df$ligand, lr_genes_df$receptor))

  # DoRothEA confidence levels A–C define the human TF–target prior.
  data(dorothea_hs, package = "dorothea")
  tf_interactions <- dorothea_hs %>%
    filter(confidence %in% c("A", "B", "C")) %>%
    select(tf, target) %>%
    distinct()

  tf_genes <- unique(c(tf_interactions$tf, tf_interactions$target))

  # Retain expressed genes present in either prior.
  all_target_genes <- intersect(c(lr_genes, tf_genes), rownames(normalized_expr))
  stopifnot(length(all_target_genes) > 0)

  final_expr <- normalized_expr[all_target_genes, , drop = FALSE]

  cat("Original genes count:", nrow(normalized_expr), "\n")
  cat("LR associated genes (for RGCCA):", sum(lr_genes %in% rownames(normalized_expr)), "\n")
  cat("TF associated genes (for RGCCA & GRN):", sum(tf_genes %in% rownames(normalized_expr)),
    "\n")
  cat("Retained functionally relevant genes:", length(all_target_genes), "\n")

  rm(normalized_expr)
  gc()
  meta_data <- as.data.frame(master_meta)

  meta_data <- meta_data %>%
    filter(cell %in% colnames(final_expr)) %>%
    arrange(match(cell, colnames(final_expr)))

  sc_expr <- final_expr[, meta_data$cell, drop = FALSE]

  rm(final_expr)
  gc()
  cell_types <- unique(meta_data$cluster)
  n_types <- length(cell_types)
  if (n_types < 2L)
    stop("At least two cell types are required.")
  if (any(ncol(sc_expr) - table(meta_data$cluster) < 2L)) {
    stop("Fewer than two cells remain after leaving one cell type out.")
  }
  cat("Detected", n_types, "cell types:", paste(cell_types, collapse = ", "), "\n")


  cor_matrix <- compute_expression_correlation(meta_data, sc_expr, cell_types)
  gc()

  expr_t <- as.matrix(sc_expr)
  rm(sc_expr)
  gc()
  message("Genes retained for GRN inference: ", nrow(expr_t))
  message(sprintf("One dense GRN matrix is approximately %.2f GiB. Several may coexist.", 8 *
    nrow(expr_t)^2/1024^3))
  all_genes <- rownames(expr_t)
  N <- ncol(expr_t)



  agg_all <- estimate_gene_network(expr_t, all_genes)
  clusters <- unique(meta_data$cluster)

  all_prior_pairs <- tf_interactions %>%
    select(gene1 = tf, gene2 = target) %>%
    mutate(g1 = pmin(gene1, gene2), g2 = pmax(gene1, gene2)) %>%
    transmute(gene1 = g1, gene2 = g2) %>%
    distinct() %>%
    filter(gene1 %in% all_genes & gene2 %in% all_genes)

  # Scale each leave-one-type-out difference by the group-to-type size ratio.
  filtered_list <- lapply(seq_along(clusters), function(i) {
    cl_name <- clusters[i]
    cl_index <- i
    message(sprintf("[%s] Processing cluster %d/%d: %s", format(Sys.time(), "%H:%M:%S"), i,
      length(clusters), cl_name))

    cells_to_remove <- meta_data$cell[meta_data$cluster == cl_name]
    K <- length(cells_to_remove)

    expr_minus <- expr_t[, !colnames(expr_t) %in% cells_to_remove, drop = FALSE]
    agg_minus <- estimate_gene_network(expr_minus, all_genes)

    net_cl <- (agg_all - agg_minus) * (N/K) + agg_minus
    rm(expr_minus, agg_minus)
    gc()

    set.seed(12345)
    net_cl[is.na(net_cl)] <- rnorm(sum(is.na(net_cl)), mean = 0, sd = 1e-06)

    upper_vals <- net_cl[upper.tri(net_cl, diag = FALSE)]
    mat_mean <- mean(upper_vals, na.rm = TRUE)
    mat_sd <- sd(upper_vals, na.rm = TRUE)

    extracted_scores <- net_cl[cbind(all_prior_pairs$gene1, all_prior_pairs$gene2)]

    cl_edges <- all_prior_pairs %>%
      mutate(Score = extracted_scores, cluster_index = cl_index, cluster_name = cl_name, Z_score = (Score -
        mat_mean)/mat_sd, p_value = pnorm(Z_score, lower.tail = FALSE), biadjacency = as.integer(p_value <
        0.05))

    rm(net_cl, upper_vals, extracted_scores)
    gc()
    return(cl_edges)
  })

  rm(agg_all, expr_t)
  gc()
  merged_grn <- bind_rows(filtered_list)
  rm(filtered_list)
  gc()

  significant_edges <- merged_grn %>%
    filter(biadjacency == 1) %>%
    transmute(V1 = as.character(gene1), V2 = as.character(gene2), V3 = as.numeric(cluster_index)) %>%
    distinct()

  cluster_map <- merged_grn %>%
    distinct(cluster_index, cluster_name) %>%
    arrange(cluster_index)

  # Each GRN must retain edges for the similarity matrix to align with RGCCA.
  if (length(cell_types) != length(unique(significant_edges$V3)))
    stop("Error: Cluster loss detected. Matrix will misalign.")
  rm(merged_grn)
  gc()
  sim_matrix <- compute_grn_similarity(as.data.frame(significant_edges), directed = FALSE)
  cn <- cluster_map$cluster_name
  rownames(sim_matrix) <- colnames(sim_matrix) <- cn

  communication_matrix <- sqrt(cor_matrix * sim_matrix)
  rownames(communication_matrix) <- colnames(communication_matrix) <- cn

  dyn_name_cor <- paste0(TARGET_DATASET, "_cor")
  dyn_name_sim <- paste0(TARGET_DATASET, "_sim")
  dyn_name_comm <- paste0(TARGET_DATASET, "_communication")

  assign(dyn_name_cor, cor_matrix, envir = environment())
  assign(dyn_name_sim, sim_matrix, envir = environment())
  assign(dyn_name_comm, communication_matrix, envir = environment())

  save(list = c(dyn_name_cor, dyn_name_sim, dyn_name_comm), file = OUTPUT_FILE, envir = environment())

  cat(sprintf("\nSaved the ASDComm network.\n"))
  cat(sprintf("Saved dynamically named matrices:\n - %s\n - %s\n - %s\nFile: %s\n", dyn_name_cor,
    dyn_name_sim, dyn_name_comm, OUTPUT_FILE))
}
