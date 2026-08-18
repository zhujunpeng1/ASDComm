################################################################################
## ASDComm core functions
## Core functions for CS-GRN inference and intercellular communication.
################################################################################

# --------------------------------------------------------------------------- #
# Prior knowledge extraction
# --------------------------------------------------------------------------- #

# Parse the merged L-R database. Multi-subunit complexes (comma/plus-delimited)
# are expanded into all pairwise combinations. Returns unique gene symbols and
# the full ligand-receptor pair table.
extract_ligand_receptor_genes <- function(lr_db_file) {
  lr_df <- read.csv(lr_db_file, stringsAsFactors = FALSE) %>%
    select(ligand = ncol(.) - 1, receptor = ncol(.)) %>%
    mutate(across(everything(), ~ str_split(as.character(.x), "[,+]"))) %>%
    rowwise() %>%
    mutate(pair = list(expand.grid(ligand = ligand, receptor = receptor,
                                    stringsAsFactors = FALSE))) %>%
    ungroup() %>%
    select(pair) %>% unnest(pair) %>%
    mutate(across(everything(), str_trim)) %>%
    filter(ligand != "", receptor != "") %>%
    drop_na()

  list(
    genes = unique(c(lr_df$ligand, lr_df$receptor)),
    pairs = lr_df
  )
}

# Load DoRothEA and keep only confidence levels A-C.
extract_tf_target_interactions <- function() {
  data(dorothea_hs, package = "dorothea", envir = environment())

  tf_int <- dorothea_hs %>%
    filter(confidence %in% c("A", "B", "C")) %>%
    select(tf, target) %>% distinct()

  list(
    genes = unique(c(tf_int$tf, tf_int$target)),
    interactions = tf_int
  )
}

# --------------------------------------------------------------------------- #
# Data preprocessing
# --------------------------------------------------------------------------- #

# Read a gzipped TSV, aggregate duplicate genes by mean, drop invariant genes
# (SD = 0), and intersect with the union of L-R and TF gene lists.
preprocess_expression_data <- function(expr_file, lr_genes, tf_genes) {
  raw_data <- fread(expr_file, sep = "\t", header = TRUE)

  agg_data <- raw_data[, lapply(.SD, mean, na.rm = TRUE), by = gene]
  agg_matrix <- as.data.frame(agg_data)
  rownames(agg_matrix) <- agg_matrix$gene
  agg_matrix <- agg_matrix[, -1]

  gene_sd <- apply(agg_matrix, 1, sd)
  norm_expr <- agg_matrix[gene_sd > 0, , drop = FALSE]

  target_genes <- intersect(c(lr_genes, tf_genes), rownames(norm_expr))
  stopifnot(length(target_genes) > 0)

  final_expr <- norm_expr[target_genes, , drop = FALSE]

  cat(sprintf("  Genes retained after functional filtering: %d / %d\n",
              length(target_genes), nrow(norm_expr)))

  return(final_expr)
}

# --------------------------------------------------------------------------- #
# RGCCA cell-type correlation
# --------------------------------------------------------------------------- #

# One expression block per cell type. RGCCA maximises pairwise covariances
# across blocks (scheme = "centroid", design matrix with diag = 0).
# Correlation of the resulting latent scores yields a cell-type �� cell-type
# correlation matrix; negative values are truncated to zero.
compute_rgcca_correlation <- function(sc_expr, meta_data) {

  cell_types <- unique(meta_data$cluster)
  n_types    <- length(cell_types)

  # Build one block per cell type
  expr_blocks <- lapply(cell_types, function(ct) {
    cells <- meta_data$cell[meta_data$cluster == ct]
    sc_expr[, cells, drop = FALSE]
  })
  names(expr_blocks) <- cell_types

  # All off-diagonal pairs connected
  design <- matrix(1, n_types, n_types)
  diag(design) <- 0
  colnames(design) <- rownames(design) <- cell_types

  gcca_result <- rgcca(blocks     = expr_blocks,
                       connection = design,
                       scale      = FALSE,
                       scheme     = "centroid",
                       ncomp      = rep(1, n_types))

  comp_mat   <- sapply(gcca_result$Y, function(x) x[, 1])
  cor_matrix <- cor(comp_mat)
  diag(cor_matrix) <- 1
  rownames(cor_matrix) <- colnames(cor_matrix) <- cell_types
  cor_matrix <- pmax(cor_matrix, 0)

  cat(sprintf("  Cell types identified: %d\n", length(cell_types)))

  list(cor_matrix = cor_matrix, cell_types = cell_types, sc_expr = sc_expr)
}

# --------------------------------------------------------------------------- #
# LIONESS GRN inference
# --------------------------------------------------------------------------- #

# Spearman correlation adjacency with locked-noise imputation for invariant
# genes (seed = 12345). Returns a square matrix over gene_list.
# Compute Spearman correlation adjacency. exp_data is genes x cells; invariant
# positions are initialised with locked noise (seed = 12345).
compute_gene_adjacency <- function(exp_data, gene_list) {
  sd_vals    <- apply(exp_data, 1, sd, na.rm = TRUE)
  keep_genes <- rownames(exp_data)[!is.na(sd_vals) & sd_vals > 0]
  keep_genes <- keep_genes[keep_genes %in% gene_list]

  set.seed(12345)
  cor_full <- matrix(rnorm(length(gene_list)^2, mean = 0, sd = 1e-6),
                     nrow = length(gene_list), ncol = length(gene_list),
                     dimnames = list(gene_list, gene_list))
  diag(cor_full) <- 1

  if (length(keep_genes) > 1) {
    cor_active <- suppressWarnings(cor(t(exp_data[keep_genes, , drop = FALSE]),
                                       method = "spearman"))
    set.seed(12345)
    cor_active[is.na(cor_active)] <- rnorm(sum(is.na(cor_active)), mean = 0, sd = 1e-6)
    cor_full[keep_genes, keep_genes] <- cor_active
  } else if (length(keep_genes) == 1) {
    cor_full[keep_genes, keep_genes] <- 1
  }
  return(cor_full)
}

# Leave-one-cluster-out LIONESS: for each cell type, remove its cells,
# recompute the adjacency, and derive the cluster-specific differential network.
# Only TF-target prior pairs are extracted; edges are retained when the
# one-tailed activation Z-score is significant (p < 0.05).
infer_cluster_grn <- function(sc_expr, tf_interactions, meta_data) {

  expr_t    <- sc_expr
  all_genes <- rownames(expr_t)
  N         <- ncol(expr_t)
  clusters  <- unique(meta_data$cluster)

  agg_all <- compute_gene_adjacency(expr_t, all_genes)

  all_prior_pairs <- tf_interactions %>%
    select(gene1 = tf, gene2 = target) %>%
    mutate(g1 = pmin(gene1, gene2), g2 = pmax(gene1, gene2)) %>%
    transmute(gene1 = g1, gene2 = g2) %>%
    distinct() %>%
    filter(gene1 %in% all_genes & gene2 %in% all_genes)

  filtered_list <- lapply(seq_along(clusters), function(i) {
    cl_name  <- clusters[i]
    cl_index <- i
    cat(sprintf("  [%s] LIONESS cluster %d/%d: %s\n",
                format(Sys.time(), "%H:%M:%S"), i, length(clusters), cl_name))

    cells_to_remove <- meta_data$cell[meta_data$cluster == cl_name]
    K <- length(cells_to_remove)

    expr_minus <- expr_t[, !colnames(expr_t) %in% cells_to_remove, drop = FALSE]
    agg_minus  <- compute_gene_adjacency(expr_minus, all_genes)

    net_cl <- (agg_all - agg_minus) * (N / K) + agg_minus

    set.seed(12345)
    net_cl[is.na(net_cl)] <- rnorm(sum(is.na(net_cl)), mean = 0, sd = 1e-6)

    upper_vals <- net_cl[upper.tri(net_cl, diag = FALSE)]
    mat_mean   <- mean(upper_vals, na.rm = TRUE)
    mat_sd     <- sd(upper_vals, na.rm = TRUE)

    # Extract prior-pair scores by direct matrix-coordinate indexing
    # (avoids materialising the full edge table).
    extracted_scores <- net_cl[cbind(all_prior_pairs$gene1, all_prior_pairs$gene2)]

    all_prior_pairs %>%
      mutate(
        Score         = extracted_scores,
        cluster_index = cl_index,
        cluster_name  = cl_name,
        Z_score       = (Score - mat_mean) / mat_sd,
        p_value       = pnorm(Z_score, lower.tail = FALSE),
        biadjacency   = as.integer(p_value < 0.05)
      )
  })

  merged_grn <- bind_rows(filtered_list)

  significant_edges <- merged_grn %>%
    filter(biadjacency == 1) %>%
    transmute(
      V1 = as.character(gene1),
      V2 = as.character(gene2),
      V3 = as.numeric(cluster_index)
    ) %>%
    distinct()

  cluster_map <- merged_grn %>%
    distinct(cluster_index, cluster_name) %>%
    arrange(cluster_index)

  list(significant_edges = significant_edges, cluster_map = cluster_map)
}

# --------------------------------------------------------------------------- #
# Network similarity
# --------------------------------------------------------------------------- #

# Jaccard-like overlap of significant edges between cell-type-specific networks.
Sim.network <- function(net, directed = FALSE){
  m <- length(unique(net[, ncol(net)]))
  n <- ncol(net)
  Sim <- matrix(NA, m, m)

  for (i in 1:(m-1)){
    for (j in (i+1):m){
      net1 <- net[which(net[, n] %in% i), 1:2]
      net2 <- net[which(net[, n] %in% j), 1:2]
      net1_graph_interin <- make_graph(c(t(net1)), directed = directed)
      net2_graph_interin <- make_graph(c(t(net2)), directed = directed)
      overlap_interin <- nrow(igraph::as_data_frame(net1_graph_interin %s% net2_graph_interin))
      Sim[i, j] <- overlap_interin / min(nrow(net1), nrow(net2))
      Sim[j, i] <- Sim[i, j]
    }
  }
  diag(Sim) <- 1
  return(Sim)
}