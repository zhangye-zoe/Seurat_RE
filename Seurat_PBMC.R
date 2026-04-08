library(Seurat)
library(Signac)
library(GenomeInfoDb)
library(EnsDb.Hsapiens.v86)
library(hdf5r)
library(biovizBase)
library(Matrix)
library(ggplot2)

set.seed(1234)

# =========================
# 0. Parameters
# =========================
input_h5 <- "data/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5"
fragments_file <- "data/pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz"

root_outdir <- "results_ratio_loop"
dir.create(root_outdir, showWarnings = FALSE, recursive = TRUE)

val_frac <- 0.2
single_fracs <- seq(0, 1.0, by = 0.2)   # 0%, 20%, 40%, 60%, 80%, 100%
rna_keep_prob <- 0.5                    # 在单模态细胞中，保留 RNA 的概率
n_pcs <- 30
lsi_start_dim <- 2
min_train_rna_cells <- 50
min_val_query_cells <- 20
min_common_features <- 50

# =========================
# Helper functions
# =========================
safe_layer_data <- function(obj, assay = NULL, layer = "data") {
  if (!is.null(assay)) {
    return(LayerData(obj, assay = assay, layer = layer))
  } else {
    return(LayerData(obj, layer = layer))
  }
}

safe_cor <- function(x, y) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (length(x) <= 1 || length(y) <= 1) return(NA_real_)
  if (all(is.na(x)) || all(is.na(y))) return(NA_real_)
  if (sd(x, na.rm = TRUE) == 0 || sd(y, na.rm = TRUE) == 0) return(NA_real_)
  cor(x, y, method = "pearson", use = "pairwise.complete.obs")
}

scale_rows <- function(mat) {
  mat <- as.matrix(mat)
  t(scale(t(mat)))
}

build_atac_object <- function(atac_mat, annotations, fragments_file) {
  atac_assay <- CreateChromatinAssay(
    counts = atac_mat,
    sep = c(":", "-"),
    annotation = annotations,
    fragments = fragments_file,
  )
  
  obj <- CreateSeuratObject(counts = atac_assay, assay = "ATAC")
  DefaultAssay(obj) <- "ATAC"
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj, min.cutoff = "q0")
  obj <- RunSVD(obj, verbose = FALSE)
  obj
}

assign_partial_modality <- function(cells, single_frac = 0.2, rna_keep_prob = 0.5) {
  n <- length(cells)
  n_single <- round(n * single_frac)
  
  single_cells <- if (n_single > 0) sample(cells, n_single, replace = FALSE) else character(0)
  paired_cells <- setdiff(cells, single_cells)
  
  modality <- setNames(rep("paired", n), cells)
  
  if (n_single > 0) {
    single_type <- ifelse(runif(n_single) < rna_keep_prob, "RNA", "ATAC")
    modality[single_cells] <- single_type
  }
  
  list(
    modality = modality,
    paired_cells = paired_cells,
    rna_only_cells = names(modality)[modality == "RNA"],
    atac_only_cells = names(modality)[modality == "ATAC"]
  )
}

save_warnings <- function(outfile) {
  zz <- file(outfile, open = "wt")
  sink(zz)
  w <- warnings()
  if (is.null(w)) {
    cat("No warnings.\n")
  } else {
    print(w)
  }
  sink()
  close(zz)
}

get_common_names <- function(...) {
  args <- list(...)
  args <- args[sapply(args, function(x) !is.null(x))]
  if (length(args) == 0) return(character(0))
  Reduce(intersect, args)
}

hit_at_k <- function(cross_dist, k = 5) {
  nq <- nrow(cross_dist)
  mean(sapply(seq_len(nq), function(i) {
    ord <- order(cross_dist[i, ])[1:min(k, ncol(cross_dist))]
    i %in% ord
  }), na.rm = TRUE)
}

# =========================
# 1. Read paired 10X multiome data
# =========================
inputdata.10x <- Read10X_h5(input_h5)

rna_counts  <- inputdata.10x$`Gene Expression`
atac_counts <- inputdata.10x$Peaks

common_cells <- intersect(colnames(rna_counts), colnames(atac_counts))
rna_counts <- rna_counts[, common_cells, drop = FALSE]
atac_counts <- atac_counts[, common_cells, drop = FALSE]

cat("RNA matrix:", dim(rna_counts), "\n")
cat("ATAC matrix:", dim(atac_counts), "\n")
cat("Common cells:", length(common_cells), "\n")

# =========================
# 2. Fixed train/validation split
# =========================
all_cells <- common_cells
n_all <- length(all_cells)
n_val <- round(n_all * val_frac)

val_cells <- sample(all_cells, size = n_val, replace = FALSE)
train_cells <- setdiff(all_cells, val_cells)

cat("Train cells:", length(train_cells), "\n")
cat("Validation cells:", length(val_cells), "\n")

# =========================
# 3. Build annotations once
# =========================
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0("chr", seqlevels(annotations))
genome(annotations) <- "hg38"

# =========================
# 4. Loop over single-modality ratios
# =========================
all_summary <- list()

for (single_frac in single_fracs) {
  ratio_label <- paste0("single_", sprintf("%03d", round(single_frac * 100)))
  outdir <- file.path(root_outdir, ratio_label)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n=============================\n")
  cat("Running ratio:", single_frac, "(", round(single_frac * 100), "% single)\n")
  cat("Output dir:", outdir, "\n")
  cat("=============================\n")
  
  set.seed(1234 + round(single_frac * 1000))
  
  # -------------------------
  # 4.1 Partial modality assignment
  # -------------------------
  train_assign <- assign_partial_modality(
    train_cells,
    single_frac = single_frac,
    rna_keep_prob = rna_keep_prob
  )
  val_assign <- assign_partial_modality(
    val_cells,
    single_frac = single_frac,
    rna_keep_prob = rna_keep_prob
  )
  
  train_paired_cells    <- train_assign$paired_cells
  train_rna_only_cells  <- train_assign$rna_only_cells
  train_atac_only_cells <- train_assign$atac_only_cells
  
  val_paired_cells    <- val_assign$paired_cells
  val_rna_only_cells  <- val_assign$rna_only_cells
  val_atac_only_cells <- val_assign$atac_only_cells
  
  # RNA reference: paired + RNA-only
  train_rna_ref_cells <- c(train_paired_cells, train_rna_only_cells)
  
  # Validation query ATAC: paired + ATAC-only
  val_query_atac_cells <- c(val_paired_cells, val_atac_only_cells)
  
  cat("Train paired:", length(train_paired_cells), "\n")
  cat("Train RNA-only:", length(train_rna_only_cells), "\n")
  cat("Train ATAC-only:", length(train_atac_only_cells), "\n")
  cat("Val paired:", length(val_paired_cells), "\n")
  cat("Val RNA-only:", length(val_rna_only_cells), "\n")
  cat("Val ATAC-only:", length(val_atac_only_cells), "\n")
  cat("Train RNA reference cells:", length(train_rna_ref_cells), "\n")
  cat("Val query ATAC cells:", length(val_query_atac_cells), "\n")
  
  if (length(train_rna_ref_cells) < min_train_rna_cells) {
    warning("Too few RNA reference cells. Skipping ratio: ", single_frac)
    next
  }
  if (length(val_query_atac_cells) < min_val_query_cells) {
    warning("Too few validation query ATAC cells. Skipping ratio: ", single_frac)
    next
  }
  
  # -------------------------
  # 4.2 Build RNA reference from TRAIN
  # -------------------------
  pbmc_rna_train <- CreateSeuratObject(
    counts = rna_counts[, train_rna_ref_cells, drop = FALSE],
    assay = "RNA"
  )
  DefaultAssay(pbmc_rna_train) <- "RNA"
  pbmc_rna_train <- NormalizeData(pbmc_rna_train, verbose = FALSE)
  pbmc_rna_train <- FindVariableFeatures(pbmc_rna_train, verbose = FALSE)
  var_gene <- VariableFeatures(pbmc_rna_train)
  
  pbmc_rna_train <- ScaleData(pbmc_rna_train, features = var_gene, verbose = FALSE)
  pbmc_rna_train <- RunPCA(pbmc_rna_train, features = var_gene, npcs = n_pcs, verbose = FALSE)
  
  n_pca_avail <- ncol(Embeddings(pbmc_rna_train[["pca"]]))
  anchor_dims <- 1:min(n_pcs, n_pca_avail)
  
  cat("Number of variable genes:", length(var_gene), "\n")
  cat("Available PCA dims in RNA train:", n_pca_avail, "\n")
  
  # -------------------------
  # 4.3 Build validation ATAC query
  # -------------------------
  pbmc_atac_val <- build_atac_object(
    atac_mat = atac_counts[, val_query_atac_cells, drop = FALSE],
    annotations = annotations,
    fragments_file = fragments_file
  )
  
  gas_val <- GeneActivity(object = pbmc_atac_val, features = var_gene)
  pbmc_atac_val[["ACTIVITY"]] <- CreateAssayObject(counts = gas_val)
  DefaultAssay(pbmc_atac_val) <- "ACTIVITY"
  pbmc_atac_val <- NormalizeData(pbmc_atac_val, verbose = FALSE)
  pbmc_atac_val <- ScaleData(
    pbmc_atac_val,
    features = rownames(pbmc_atac_val[["ACTIVITY"]]),
    verbose = FALSE
  )
  
  n_lsi_val <- ncol(Embeddings(pbmc_atac_val[["lsi"]]))
  if (n_lsi_val < lsi_start_dim) {
    warning("Insufficient LSI dims. Skipping ratio: ", single_frac)
    next
  }
  transfer_dims <- lsi_start_dim:min(n_pcs, n_lsi_val)
  
  cat("Available LSI dims in ATAC val:", n_lsi_val, "\n")
  cat("Anchor dims used:", paste(range(anchor_dims), collapse = ":"), "\n")
  cat("TransferData dims used:", paste(range(transfer_dims), collapse = ":"), "\n")
  
  # -------------------------
  # 4.4 Learn anchors and transfer
  # -------------------------
  transfer.anchors.val <- FindTransferAnchors(
    reference = pbmc_rna_train,
    query = pbmc_atac_val,
    features = var_gene,
    reference.assay = "RNA",
    query.assay = "ACTIVITY",
    reduction = "cca",
    dims = anchor_dims
  )
  
  refdata_train <- safe_layer_data(
    pbmc_rna_train, assay = "RNA", layer = "data"
  )[var_gene, , drop = FALSE]
  
  imputation_val <- TransferData(
    anchorset = transfer.anchors.val,
    refdata = refdata_train,
    weight.reduction = pbmc_atac_val[["lsi"]],
    dims = transfer_dims
  )
  
  pred_rna_val_raw <- GetAssayData(imputation_val, layer = "data")
  true_rna_val_raw <- safe_layer_data(
    CreateSeuratObject(
      counts = rna_counts[, val_query_atac_cells, drop = FALSE],
      assay = "RNA"
    ) |> NormalizeData(verbose = FALSE),
    assay = "RNA",
    layer = "data"
  )
  atac_activity_val_raw <- safe_layer_data(
    pbmc_atac_val, assay = "ACTIVITY", layer = "data"
  )
  
  # 关键修复：统一 feature / cell 交集，避免 subscript out of bounds
  common_features <- get_common_names(
    var_gene,
    rownames(refdata_train),
    rownames(pred_rna_val_raw),
    rownames(true_rna_val_raw),
    rownames(atac_activity_val_raw)
  )
  
  common_query_cells <- get_common_names(
    val_query_atac_cells,
    colnames(pred_rna_val_raw),
    colnames(true_rna_val_raw),
    colnames(atac_activity_val_raw)
  )
  
  cat("Common features used:", length(common_features), "\n")
  cat("Common query cells used:", length(common_query_cells), "\n")
  
  if (length(common_features) < min_common_features) {
    warning("Too few common features. Skipping ratio: ", single_frac)
    next
  }
  if (length(common_query_cells) < min_val_query_cells) {
    warning("Too few common query cells after intersect. Skipping ratio: ", single_frac)
    next
  }
  
  pred_rna_val <- pred_rna_val_raw[common_features, common_query_cells, drop = FALSE]
  true_rna_val <- true_rna_val_raw[common_features, common_query_cells, drop = FALSE]
  atac_activity_val <- atac_activity_val_raw[common_features, common_query_cells, drop = FALSE]
  
  cat("Predicted RNA matrix:", dim(pred_rna_val), "\n")
  cat("True RNA matrix:", dim(true_rna_val), "\n")
  cat("ATAC activity matrix:", dim(atac_activity_val), "\n")
  
  # -------------------------
  # 4.5 T2 evaluation
  # -------------------------
  pred_mat <- as.matrix(pred_rna_val)
  true_mat <- as.matrix(true_rna_val)
  
  # cell-wise Pearson
  cell_cor <- sapply(common_query_cells, function(cell) {
    safe_cor(pred_mat[, cell], true_mat[, cell])
  })
  
  # optional: gene-wise Pearson
  gene_cor <- sapply(common_features, function(g) {
    safe_cor(pred_mat[g, ], true_mat[g, ])
  })
  
  mse <- mean((pred_mat - true_mat)^2, na.rm = TRUE)
  rmse <- sqrt(mse)
  
  t2_metrics <- data.frame(
    metric = c("pearson_cell_mean", "pearson_gene_mean", "rmse"),
    value = c(
      mean(cell_cor, na.rm = TRUE),
      mean(gene_cor, na.rm = TRUE),
      rmse
    )
  )
  
  write.csv(t2_metrics, file.path(outdir, "T2_metrics.csv"), row.names = FALSE)
  write.csv(
    data.frame(cell = common_query_cells, cellwise_pearson = cell_cor),
    file.path(outdir, "T2_cellwise_pearson.csv"),
    row.names = FALSE
  )
  write.csv(
    data.frame(gene = common_features, genewise_pearson = gene_cor),
    file.path(outdir, "T2_genewise_pearson.csv"),
    row.names = FALSE
  )
  
  cat("\n===== T2 Metrics =====\n")
  print(t2_metrics)
  
  # -------------------------
  # 4.6 T1 evaluation
  # -------------------------
  true_mat <- as.matrix(true_rna_val)
  pred_mat <- as.matrix(pred_rna_val)
  
  colnames(true_mat) <- paste0("true_", colnames(true_mat))
  colnames(pred_mat) <- paste0("pred_", colnames(pred_mat))
  
  mix_counts <- cbind(true_mat, pred_mat)
  
  stopifnot(!any(duplicated(colnames(mix_counts))))
  stopifnot(!any(duplicated(rownames(mix_counts))))
  
  pbmc_mix <- CreateSeuratObject(
    counts = mix_counts,
    assay = "RNA"
  )
  
  pbmc_mix$group <- c(
    rep("True_RNA", ncol(true_mat)),
    rep("Pred_from_ATAC", ncol(pred_mat))
  )
  
  DefaultAssay(pbmc_mix) <- "RNA"
  pbmc_mix <- NormalizeData(pbmc_mix, verbose = FALSE)
  pbmc_mix <- ScaleData(pbmc_mix, features = common_features, verbose = FALSE)
  pbmc_mix <- RunPCA(
    pbmc_mix,
    features = common_features,
    npcs = min(30, length(common_features), ncol(pbmc_mix) - 1),
    verbose = FALSE
  )
  
  emb <- Embeddings(pbmc_mix[["pca"]])
  if (ncol(emb) < 2) {
    warning("PCA dimension < 2. Skipping ratio: ", single_frac)
    next
  }
  
  # 这里你也可以改成前 10/20/30 维，而不是只用 2 维
  use_dims <- 1:min(30, ncol(emb))
  emb <- emb[, use_dims, drop = FALSE]
  
  true_cells_mix <- paste0("true_", colnames(true_rna_val))
  pred_cells_mix <- paste0("pred_", colnames(pred_rna_val))
  
  emb_true <- emb[true_cells_mix, , drop = FALSE]
  emb_pred <- emb[pred_cells_mix, , drop = FALSE]
  
  # pairwise distance matrix: n_query x n_query
  dist_mat <- as.matrix(dist(rbind(emb_true, emb_pred)))
  nq <- nrow(emb_true)
  cross_dist <- dist_mat[1:nq, (nq + 1):(2 * nq), drop = FALSE]
  
  # matched pair distance
  diag_dist <- diag(cross_dist)
  paired_dist <- as.numeric(diag_dist)
  names(paired_dist) <- common_query_cells
  
  # FOSCTTM
  foscttm_each <- sapply(seq_len(nq), function(i) {
    mean(cross_dist[i, ] < paired_dist[i])
  })
  names(foscttm_each) <- common_query_cells
  
  # Top-k retrieval accuracy
  top1_acc  <- hit_at_k(cross_dist, k = 1)
  top5_acc  <- hit_at_k(cross_dist, k = 5)
  top10_acc <- hit_at_k(cross_dist, k = 10)
  
  # 仍然保留最近邻索引，方便导出
  nn_idx <- apply(cross_dist, 1, which.min)
  nn_match <- (nn_idx == seq_len(nq))
  
  t1_metrics <- data.frame(
    metric = c("FOSCTTM", "Top1_ACC", "Top5_ACC", "Top10_ACC"),
    value = c(
      mean(foscttm_each, na.rm = TRUE),
      top1_acc,
      top5_acc,
      top10_acc
    )
  )
  
  write.csv(
    data.frame(
      cell = common_query_cells,
      FOSCTTM = foscttm_each[common_query_cells],
      paired_dist = paired_dist[common_query_cells],
      Top1_match = nn_match
    ),
    file.path(outdir, "T1_per_cell_metrics.csv"),
    row.names = FALSE
  )
  
  cat("\n===== T1 Metrics =====\n")
  print(t1_metrics)
  
  # -------------------------
  # 4.7 Basic plots
  # -------------------------
  split_counts <- c(
    length(train_paired_cells), length(train_rna_only_cells), length(train_atac_only_cells),
    length(val_paired_cells), length(val_rna_only_cells), length(val_atac_only_cells)
  )
  names(split_counts) <- c(
    "train_paired", "train_rna_only", "train_atac_only",
    "val_paired", "val_rna_only", "val_atac_only"
  )
  
  pdf(file.path(outdir, "Fig1_split_summary_barplot.pdf"), width = 8, height = 5)
  barplot(
    split_counts,
    las = 2,
    col = "grey70",
    main = paste0("Split summary: ", round(single_frac * 100), "% single"),
    ylab = "Number of cells"
  )
  dev.off()
  
  pdf(file.path(outdir, "Fig2_cellwise_pearson_hist.pdf"), width = 7, height = 5)
  hist(
    cell_cor, breaks = 30, col = "grey70", border = "white",
    main = paste0("Cell-wise Pearson (", round(single_frac * 100), "% single)"),
    xlab = "Pearson r"
  )
  abline(v = mean(cell_cor, na.rm = TRUE), lwd = 2, lty = 2)
  dev.off()
  
  pdf(file.path(outdir, "Fig3_genewise_pearson_hist.pdf"), width = 7, height = 5)
  hist(
    gene_cor, breaks = 30, col = "grey70", border = "white",
    main = paste0("Gene-wise Pearson (", round(single_frac * 100), "% single)"),
    xlab = "Pearson r"
  )
  abline(v = mean(gene_cor, na.rm = TRUE), lwd = 2, lty = 2)
  dev.off()
  
  true_vec <- as.vector(as.matrix(true_rna_val))
  pred_vec <- as.vector(as.matrix(pred_rna_val))
  set.seed(1234)
  n_sample <- min(20000, length(true_vec))
  idx <- sample(seq_along(true_vec), n_sample)
  
  pdf(file.path(outdir, "Fig4_global_pred_vs_true_scatter.pdf"), width = 6, height = 6)
  plot(
    true_vec[idx], pred_vec[idx],
    pch = 16, cex = 0.4, col = rgb(0, 0, 0, 0.25),
    xlab = "True RNA expression",
    ylab = "Predicted RNA expression",
    main = paste0("Predicted vs true (", round(single_frac * 100), "% single)")
  )
  abline(0, 1, lwd = 2, lty = 2, col = "red")
  dev.off()
  
  plot_df <- data.frame(
    PC1 = emb[, 1],
    PC2 = emb[, 2],
    type = pbmc_mix$group
  )
  
  pdf(file.path(outdir, "Fig5_pca_true_vs_pred.pdf"), width = 7, height = 6)
  plot(
    plot_df$PC1, plot_df$PC2,
    col = ifelse(plot_df$type == "Pred_from_ATAC", "tomato", "steelblue"),
    pch = 16,
    xlab = "PC1", ylab = "PC2",
    main = paste0("PCA: true vs predicted (", round(single_frac * 100), "% single)")
  )
  legend(
    "topright",
    legend = c("True RNA", "Predicted RNA"),
    col = c("steelblue", "tomato"),
    pch = 16,
    bty = "n"
  )
  dev.off()
  
  pdf(file.path(outdir, "Fig6_paired_distance_hist.pdf"), width = 7, height = 5)
  hist(
    paired_dist, breaks = 30, col = "grey70", border = "white",
    main = paste0("Paired distance in PCA (", round(single_frac * 100), "% single)"),
    xlab = "Euclidean distance"
  )
  abline(v = mean(paired_dist, na.rm = TRUE), lwd = 2, lty = 2)
  dev.off()
  
  # -------------------------
  # 4.8 Heatmap and examples
  # -------------------------
  top_n <- 30
  gene_cor_valid <- gene_cor[!is.na(gene_cor)]
  top_genes <- names(sort(gene_cor_valid, decreasing = TRUE))[1:min(top_n, length(gene_cor_valid))]
  
  if (length(top_genes) > 1) {
    true_top <- as.matrix(true_rna_val[top_genes, , drop = FALSE])
    pred_top <- as.matrix(pred_rna_val[top_genes, , drop = FALSE])
    
    true_top_z <- scale_rows(true_top)
    pred_top_z <- scale_rows(pred_top)
    
    heatmap_mat <- cbind(true_top_z, pred_top_z)
    colnames(heatmap_mat) <- c(
      paste0("T_", colnames(true_top_z)),
      paste0("P_", colnames(pred_top_z))
    )
    
    pdf(file.path(outdir, "Fig7_top_gene_heatmap.pdf"), width = 10, height = 8)
    heatmap(
      heatmap_mat,
      Rowv = NA,
      Colv = NA,
      scale = "none",
      labRow = top_genes,
      labCol = FALSE,
      main = paste0("Top predicted genes (", round(single_frac * 100), "% single)")
    )
    dev.off()
  }
  
  cell_cor_valid <- cell_cor[!is.na(cell_cor)]
  if (length(cell_cor_valid) >= 3) {
    ordered_cells <- names(sort(cell_cor_valid, decreasing = TRUE))
    best_cell <- ordered_cells[1]
    worst_cell <- ordered_cells[length(ordered_cells)]
    median_cell <- ordered_cells[round(length(ordered_cells) / 2)]
    
    example_cells <- c(best_cell, median_cell, worst_cell)
    example_labels <- c("Best", "Median", "Worst")
    
    pdf(file.path(outdir, "Fig8_example_cells_scatter.pdf"), width = 15, height = 5)
    par(mfrow = c(1, 3))
    for (i in seq_along(example_cells)) {
      cell <- example_cells[i]
      plot(
        true_rna_val[, cell],
        pred_rna_val[, cell],
        pch = 16, cex = 0.5, col = rgb(0, 0, 0, 0.25),
        xlab = "True RNA", ylab = "Predicted RNA",
        main = paste0(example_labels[i], " cell\n", cell, "\nr = ", round(cell_cor[cell], 3))
      )
      abline(0, 1, lwd = 2, lty = 2, col = "red")
    }
    dev.off()
    par(mfrow = c(1, 1))
  }
  
  if (length(gene_cor_valid) >= 15) {
    top_k <- 15
    top_genes_bar <- sort(gene_cor_valid, decreasing = TRUE)[1:top_k]
    bottom_genes_bar <- sort(gene_cor_valid, decreasing = FALSE)[1:top_k]
    
    pdf(file.path(outdir, "Fig9_top_bottom_genes_barplot.pdf"), width = 12, height = 6)
    par(mfrow = c(1, 2), mar = c(8, 4, 3, 1))
    barplot(top_genes_bar, las = 2, main = "Top genes", ylab = "Gene-wise Pearson r", col = "steelblue")
    barplot(bottom_genes_bar, las = 2, main = "Bottom genes", ylab = "Gene-wise Pearson r", col = "tomato")
    dev.off()
    par(mfrow = c(1, 1))
  }
  
  cell_cor_sorted <- sort(cell_cor, decreasing = TRUE)
  pdf(file.path(outdir, "Fig10_sorted_cellwise_correlation.pdf"), width = 8, height = 5)
  plot(
    seq_along(cell_cor_sorted), cell_cor_sorted,
    type = "l", lwd = 2,
    xlab = "Validation cells (sorted)",
    ylab = "Cell-wise Pearson r",
    main = paste0("Cell-wise performance (", round(single_frac * 100), "% single)")
  )
  abline(h = mean(cell_cor, na.rm = TRUE), lty = 2)
  dev.off()
  
  # -------------------------
  # 4.9 UMAP: true vs predicted RNA
  # -------------------------
  DefaultAssay(pbmc_mix) <- "RNA"
  pbmc_mix <- RunUMAP(
    pbmc_mix,
    reduction = "pca",
    dims = 1:min(30, ncol(Embeddings(pbmc_mix[["pca"]]))),
    reduction.name = "umap_joint",
    reduction.key = "UMAPJ_",
    verbose = FALSE
  )
  
  umap_emb <- Embeddings(pbmc_mix[["umap_joint"]])
  umap_df <- data.frame(
    UMAP1 = umap_emb[, 1],
    UMAP2 = umap_emb[, 2],
    type = pbmc_mix$group,
    cell = rownames(umap_emb)
  )
  
  pdf(file.path(outdir, "Fig11_umap_joint_true_vs_pred.pdf"), width = 7, height = 6)
  plot(
    umap_df$UMAP1, umap_df$UMAP2,
    col = ifelse(umap_df$type == "Pred_from_ATAC", "tomato", "steelblue"),
    pch = 16,
    xlab = "UMAP1", ylab = "UMAP2",
    main = paste0("UMAP: true vs predicted (", round(single_frac * 100), "% single)")
  )
  legend(
    "topright",
    legend = c("True RNA", "Predicted RNA"),
    col = c("steelblue", "tomato"),
    pch = 16,
    bty = "n"
  )
  dev.off()
  
  pdf(file.path(outdir, "Fig12_umap_true_pred_separate.pdf"), width = 12, height = 5)
  par(mfrow = c(1, 2))
  idx_true <- umap_df$type == "True_RNA"
  idx_pred <- umap_df$type == "Pred_from_ATAC"
  
  plot(
    umap_df$UMAP1[idx_true], umap_df$UMAP2[idx_true],
    col = "steelblue", pch = 16,
    xlab = "UMAP1", ylab = "UMAP2",
    main = "True RNA"
  )
  plot(
    umap_df$UMAP1[idx_pred], umap_df$UMAP2[idx_pred],
    col = "tomato", pch = 16,
    xlab = "UMAP1", ylab = "UMAP2",
    main = "Predicted RNA"
  )
  dev.off()
  par(mfrow = c(1, 1))
  
  true_cells_mix <- paste0("true_", colnames(true_rna_val))
  pred_cells_mix <- paste0("pred_", colnames(pred_rna_val))
  umap_true <- umap_emb[true_cells_mix, , drop = FALSE]
  umap_pred <- umap_emb[pred_cells_mix, , drop = FALSE]
  
  set.seed(1234)
  n_show <- min(200, nrow(umap_true))
  show_idx <- sample(seq_len(nrow(umap_true)), n_show)
  
  pdf(file.path(outdir, "Fig13_umap_paired_lines.pdf"), width = 7, height = 6)
  plot(
    umap_emb[, 1], umap_emb[, 2],
    col = ifelse(pbmc_mix$group == "Pred_from_ATAC", "tomato", "steelblue"),
    pch = 16, cex = 0.6,
    xlab = "UMAP1", ylab = "UMAP2",
    main = "Paired true-predicted cells in UMAP"
  )
  for (i in show_idx) {
    segments(
      x0 = umap_true[i, 1], y0 = umap_true[i, 2],
      x1 = umap_pred[i, 1], y1 = umap_pred[i, 2],
      col = rgb(0, 0, 0, 0.2)
    )
  }
  legend(
    "topright",
    legend = c("True RNA", "Predicted RNA"),
    col = c("steelblue", "tomato"),
    pch = 16,
    bty = "n"
  )
  dev.off()
  
  umap_true_df <- data.frame(
    UMAP1 = umap_true[, 1],
    UMAP2 = umap_true[, 2],
    cell = colnames(true_rna_val),
    cell_cor = cell_cor[colnames(true_rna_val)]
  )
  
  pal <- colorRampPalette(c("tomato", "gold", "steelblue"))(100)
  cor_cut <- cut(umap_true_df$cell_cor, breaks = 100, include.lowest = TRUE)
  pt_cols <- pal[as.integer(cor_cut)]
  
  pdf(file.path(outdir, "Fig14_umap_true_colored_by_cellcor.pdf"), width = 7, height = 6)
  plot(
    umap_true_df$UMAP1, umap_true_df$UMAP2,
    col = pt_cols, pch = 16,
    xlab = "UMAP1", ylab = "UMAP2",
    main = "True RNA UMAP colored by prediction quality"
  )
  dev.off()
  
  # names(paired_dist) <- colnames(true_rna_val)
  # umap_true_df$paired_dist <- paired_dist[colnames(true_rna_val)]
  umap_true_df$paired_dist <- paired_dist[umap_true_df$cell]
  
  pal2 <- colorRampPalette(c("steelblue", "gold", "tomato"))(100)
  dist_cut <- cut(umap_true_df$paired_dist, breaks = 100, include.lowest = TRUE)
  pt_cols2 <- pal2[as.integer(dist_cut)]
  
  pdf(file.path(outdir, "Fig15_umap_true_colored_by_pairedDist.pdf"), width = 7, height = 6)
  plot(
    umap_true_df$UMAP1, umap_true_df$UMAP2,
    col = pt_cols2, pch = 16,
    xlab = "UMAP1", ylab = "UMAP2",
    main = "True RNA UMAP colored by paired distance"
  )
  dev.off()
  
  best_cells <- head(names(sort(cell_cor_valid, decreasing = TRUE)), 20)
  worst_cells <- tail(names(sort(cell_cor_valid, decreasing = TRUE)), 20)
  
  umap_pred_df <- data.frame(
    UMAP1 = umap_pred[, 1],
    UMAP2 = umap_pred[, 2],
    cell = colnames(pred_rna_val)
  )
  
  label_group <- rep("Other", nrow(umap_pred_df))
  names(label_group) <- umap_pred_df$cell
  label_group[best_cells] <- "Best"
  label_group[worst_cells] <- "Worst"
  umap_pred_df$group <- label_group[umap_pred_df$cell]
  
  pdf(file.path(outdir, "Fig16_umap_pred_highlight_best_worst.pdf"), width = 7, height = 6)
  plot(
    umap_pred_df$UMAP1, umap_pred_df$UMAP2,
    col = ifelse(umap_pred_df$group == "Best", "steelblue",
                 ifelse(umap_pred_df$group == "Worst", "tomato", "grey80")),
    pch = 16,
    xlab = "UMAP1", ylab = "UMAP2",
    main = "Predicted RNA UMAP with best/worst cells"
  )
  legend(
    "topright",
    legend = c("Best", "Worst", "Other"),
    col = c("steelblue", "tomato", "grey80"),
    pch = 16,
    bty = "n"
  )
  dev.off()
  
  # -------------------------
  # 4.10 coembed-style UMAP: True RNA + predicted RNA from ATAC
  # -------------------------
  rna_data <- as.matrix(true_rna_val)
  atac_data <- as.matrix(pred_rna_val)
  
  # 保证 feature / cell 对齐
  common_features_coembed <- intersect(rownames(rna_data), rownames(atac_data))
  common_cells_coembed <- intersect(colnames(rna_data), colnames(atac_data))
  
  rna_data <- rna_data[common_features_coembed, common_cells_coembed, drop = FALSE]
  atac_data <- atac_data[common_features_coembed, common_cells_coembed, drop = FALSE]
  
  colnames(rna_data) <- paste0(colnames(rna_data), "_rna")
  colnames(atac_data) <- paste0(colnames(atac_data), "_atac")
  
  coembed_data <- cbind(rna_data, atac_data)
  
  stopifnot(!any(duplicated(colnames(coembed_data))))
  stopifnot(!any(duplicated(rownames(coembed_data))))
  
  coembed <- CreateSeuratObject(counts = coembed_data, assay = "RNA")
  coembed$modality <- c(
    rep("RNA", ncol(rna_data)),
    rep("ATAC", ncol(atac_data))
  )
  
  DefaultAssay(coembed) <- "RNA"
  coembed <- NormalizeData(coembed, verbose = FALSE)
  
  # 和 demo 保持一致：直接覆盖 data layer 为 coembed_data
  LayerData(coembed, assay = "RNA", layer = "data") <- coembed_data
  
  coembed <- ScaleData(
    coembed,
    features = common_features_coembed,
    do.scale = FALSE,
    verbose = FALSE
  )
  coembed <- RunPCA(
    coembed,
    features = common_features_coembed,
    npcs = min(30, length(common_features_coembed), ncol(coembed) - 1),
    verbose = FALSE
  )
  coembed <- RunUMAP(
    coembed,
    dims = 1:min(30, ncol(Embeddings(coembed[["pca"]]))),
    verbose = FALSE
  )
  
  pdf(file.path(outdir, "Fig17_coembed_umap_rna_vs_atac.pdf"), width = 7, height = 5)
  print(
    DimPlot(coembed, group.by = "modality", pt.size = 1) +
      ggtitle(paste0("Co-embedding UMAP: RNA vs ATAC-imputed RNA (", round(single_frac * 100), "% single)"))
  )
  dev.off()
  
  pdf(file.path(outdir, "Fig18_coembed_umap_split.pdf"), width = 12, height = 5)
  print(
    DimPlot(coembed, group.by = "modality", split.by = "modality", pt.size = 1, ncol = 2) +
      ggtitle(paste0("Co-embedding UMAP split: RNA vs ATAC-imputed RNA (", round(single_frac * 100), "% single)"))
  )
  dev.off()
  
  # -------------------------
  # 4.11 Save objects
  # -------------------------
  saveRDS(pbmc_rna_train, file.path(outdir, "pbmc_rna_train.rds"))
  saveRDS(pbmc_atac_val, file.path(outdir, "pbmc_atac_val.rds"))
  saveRDS(transfer.anchors.val, file.path(outdir, "transfer_anchors_val.rds"))
  saveRDS(imputation_val, file.path(outdir, "imputation_val.rds"))
  saveRDS(pred_rna_val, file.path(outdir, "pred_rna_val.rds"))
  saveRDS(true_rna_val, file.path(outdir, "true_rna_val.rds"))
  saveRDS(atac_activity_val, file.path(outdir, "atac_activity_val.rds"))
  saveRDS(pbmc_mix, file.path(outdir, "pbmc_mix.rds"))
  saveRDS(coembed, file.path(outdir, "coembed.rds"))
  
  split_info <- list(
    single_frac = single_frac,
    train_cells = train_cells,
    val_cells = val_cells,
    train_paired_cells = train_paired_cells,
    train_rna_only_cells = train_rna_only_cells,
    train_atac_only_cells = train_atac_only_cells,
    val_paired_cells = val_paired_cells,
    val_rna_only_cells = val_rna_only_cells,
    val_atac_only_cells = val_atac_only_cells,
    train_rna_ref_cells = train_rna_ref_cells,
    val_query_atac_cells = val_query_atac_cells,
    common_query_cells = common_query_cells,
    common_features = common_features,
    anchor_dims = anchor_dims,
    transfer_dims = transfer_dims
  )
  saveRDS(split_info, file.path(outdir, "split_info.rds"))
  
  save_warnings(file.path(outdir, "warnings.txt"))
  writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
  
  # -------------------------
  # 4.12 Collect summary
  # -------------------------
  all_summary[[ratio_label]] <- data.frame(
    ratio_label = ratio_label,
    single_frac = single_frac,
    train_paired = length(train_paired_cells),
    train_rna_only = length(train_rna_only_cells),
    train_atac_only = length(train_atac_only_cells),
    val_paired = length(val_paired_cells),
    val_rna_only = length(val_rna_only_cells),
    val_atac_only = length(val_atac_only_cells),
    query_cells = length(common_query_cells),
    common_features = length(common_features),
    cellwise_pearson_mean = mean(cell_cor, na.rm = TRUE),
    genewise_pearson_mean = mean(gene_cor, na.rm = TRUE),
    mse = mse,
    paired_pca_distance_mean = mean(paired_dist, na.rm = TRUE),
    paired_pca_distance_median = median(paired_dist, na.rm = TRUE),
    foscttm = mean(foscttm_each, na.rm = TRUE),
    top1_acc = top1_acc,
    top5_acc = top5_acc,
    top10_acc = top10_acc
  )
  
  cat("\n===== Finished ratio:", single_frac, "=====\n")
}

# =========================
# 5. Save overall summary
# =========================
if (length(all_summary) > 0) {
  summary_df <- do.call(rbind, all_summary)
  write.csv(summary_df, file.path(root_outdir, "summary_all_ratios.csv"), row.names = FALSE)
  
  pdf(file.path(root_outdir, "summary_ratio_vs_metrics.pdf"), width = 12, height = 4)
  par(mfrow = c(1, 3))
  
  plot(
    summary_df$single_frac, summary_df$cellwise_pearson_mean,
    type = "b", pch = 16,
    xlab = "Single-modality fraction",
    ylab = "Mean cell-wise Pearson",
    main = "T2 cell-level performance"
  )
  
  plot(
    summary_df$single_frac, summary_df$genewise_pearson_mean,
    type = "b", pch = 16,
    xlab = "Single-modality fraction",
    ylab = "Mean gene-wise Pearson",
    main = "T2 gene-level performance"
  )
  
  plot(
    summary_df$single_frac, summary_df$paired_pca_distance_mean,
    type = "b", pch = 16,
    xlab = "Single-modality fraction",
    ylab = "Mean paired PCA distance",
    main = "T1 alignment"
  )
  
  dev.off()
  par(mfrow = c(1, 1))
}

cat("\nAll runs completed.\n")