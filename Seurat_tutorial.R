library(Seurat)
library(Signac)
library(GenomeInfoDb)
library(EnsDb.Hsapiens.v86)
library(hdf5r)
library(biovizBase)
library(Matrix)

set.seed(1234)

# =========================
# 0. Parameters
# =========================
input_h5 <- "data/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5"
fragments_file <- "data/pbmc_granulocyte_sorted_10k_atac_fragments.tsv.gz"
outdir <- "result_unpaired_fixed"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

val_frac <- 0.2
single_fracs <- seq(0, 1.0, by = 0.2)   # 0%, 20%, 40%, ..., 100%
rna_keep_prob <- 0.5
n_pcs <- 30
lsi_start_dim <- 2
min_train_rna_cells <- 50
min_val_query_cells <- 20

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
  if (sd(x) == 0 || sd(y) == 0) return(NA_real_)
  cor(x, y, method = "pearson")
}

assign_single_modality <- function(cells, rna_keep_prob = 0.5) {
  keep <- ifelse(runif(length(cells)) < rna_keep_prob, "RNA", "ATAC")
  names(keep) <- cells
  keep
}

build_atac_object <- function(atac_mat, annotations, fragments_file) {
  atac_assay <- CreateChromatinAssay(
    counts = atac_mat,
    sep = c(":", "-"),
    annotation = annotations,
    fragments = fragments_file
  )
  
  obj <- CreateSeuratObject(counts = atac_assay, assay = "ATAC")
  DefaultAssay(obj) <- "ATAC"
  obj <- RunTFIDF(obj)
  obj <- FindTopFeatures(obj, min.cutoff = "q0")
  obj <- RunSVD(obj, verbose = FALSE)
  obj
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
# 2. Train/validation split
# =========================
all_cells <- common_cells
n_all <- length(all_cells)
n_val <- round(n_all * val_frac)

val_cells <- sample(all_cells, size = n_val, replace = FALSE)
train_cells <- setdiff(all_cells, val_cells)

cat("Train cells:", length(train_cells), "\n")
cat("Validation cells:", length(val_cells), "\n")

# =========================
# 3. Randomly mask one modality in train/val
# =========================
train_keep <- assign_single_modality(train_cells, rna_keep_prob = rna_keep_prob)
val_keep   <- assign_single_modality(val_cells,   rna_keep_prob = rna_keep_prob)

train_rna_cells  <- names(train_keep)[train_keep == "RNA"]
train_atac_cells <- names(train_keep)[train_keep == "ATAC"]

val_rna_cells    <- names(val_keep)[val_keep == "RNA"]
val_atac_cells   <- names(val_keep)[val_keep == "ATAC"]

cat("Train RNA-only cells:", length(train_rna_cells), "\n")
cat("Train ATAC-only cells:", length(train_atac_cells), "\n")
cat("Val RNA-only cells:", length(val_rna_cells), "\n")
cat("Val ATAC-only cells:", length(val_atac_cells), "\n")

if (length(train_rna_cells) < min_train_cells || length(train_atac_cells) < min_train_cells) {
  stop("Too few RNA-only or ATAC-only cells in training split. Adjust seed or probabilities.")
}
if (length(val_atac_cells) < min_val_atac_cells) {
  stop("Too few ATAC-only cells in validation split for evaluation. Adjust seed or probabilities.")
}

# =========================
# 4. Build RNA reference from TRAIN RNA-only cells
# =========================
pbmc_rna_train <- CreateSeuratObject(
  counts = rna_counts[, train_rna_cells, drop = FALSE],
  assay = "RNA"
)
DefaultAssay(pbmc_rna_train) <- "RNA"
pbmc_rna_train <- NormalizeData(pbmc_rna_train, verbose = FALSE)
pbmc_rna_train <- FindVariableFeatures(pbmc_rna_train, verbose = FALSE)
var_gene <- VariableFeatures(pbmc_rna_train)

pbmc_rna_train <- ScaleData(pbmc_rna_train, features = var_gene, verbose = FALSE)
pbmc_rna_train <- RunPCA(pbmc_rna_train, features = var_gene, npcs = n_pcs, verbose = FALSE)

n_pca_avail <- ncol(Embeddings(pbmc_rna_train[["pca"]]))
cat("Number of variable genes:", length(var_gene), "\n")
cat("Available PCA dims in RNA train:", n_pca_avail, "\n")

# =========================
# 5. Build annotations
# =========================
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevels(annotations) <- paste0("chr", seqlevels(annotations))
genome(annotations) <- "hg38"

# =========================
# 6. Build TRAIN ATAC-only object
# （保留用于数据划分统计，但不再拿它建 val 的 anchors）
# =========================
pbmc_atac_train <- build_atac_object(
  atac_mat = atac_counts[, train_atac_cells, drop = FALSE],
  annotations = annotations,
  fragments_file = fragments_file
)

gas_train <- GeneActivity(object = pbmc_atac_train, features = var_gene)
pbmc_atac_train[["ACTIVITY"]] <- CreateAssayObject(counts = gas_train)
DefaultAssay(pbmc_atac_train) <- "ACTIVITY"
pbmc_atac_train <- NormalizeData(pbmc_atac_train, verbose = FALSE)
pbmc_atac_train <- ScaleData(
  pbmc_atac_train,
  features = rownames(pbmc_atac_train[["ACTIVITY"]]),
  verbose = FALSE
)

n_lsi_train <- ncol(Embeddings(pbmc_atac_train[["lsi"]]))
cat("Available LSI dims in ATAC train:", n_lsi_train, "\n")

# =========================
# 7. Build VAL ATAC-only query object
# =========================
pbmc_atac_val <- build_atac_object(
  atac_mat = atac_counts[, val_atac_cells, drop = FALSE],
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
cat("Available LSI dims in ATAC val:", n_lsi_val, "\n")

# =========================
# 8. Learn anchors DIRECTLY for VAL query
# 关键修复：query 必须是 pbmc_atac_val
# =========================
anchor_dims <- 1:min(n_pcs, n_pca_avail)

transfer.anchors.val <- FindTransferAnchors(
  reference = pbmc_rna_train,
  query = pbmc_atac_val,
  features = var_gene,
  reference.assay = "RNA",
  query.assay = "ACTIVITY",
  reduction = "cca",
  dims = anchor_dims
)

cat("Anchor dims used:", paste(range(anchor_dims), collapse = ":"), "\n")

# =========================
# 9. Predict RNA on VAL ATAC-only cells
# =========================
if (n_lsi_val < lsi_start_dim) {
  stop("LSI dimensions are insufficient for TransferData. Check RunSVD result.")
}
transfer_dims <- lsi_start_dim:min(n_pcs, n_lsi_val)
cat("TransferData dims used:", paste(range(transfer_dims), collapse = ":"), "\n")

refdata_train <- safe_layer_data(pbmc_rna_train, assay = "RNA", layer = "data")[var_gene, , drop = FALSE]

imputation_val <- TransferData(
  anchorset = transfer.anchors.val,
  refdata = refdata_train,
  weight.reduction = pbmc_atac_val[["lsi"]],
  dims = transfer_dims
)

pred_rna_val <- GetAssayData(imputation_val, layer = "data")
pred_rna_val <- pred_rna_val[var_gene, val_atac_cells, drop = FALSE]

cat("Predicted RNA matrix:", dim(pred_rna_val), "\n")

# =========================
# 10. Hidden ground-truth RNA for VAL ATAC-only cells
#     (用于评估，不暴露给模型)
# =========================
pbmc_rna_val_truth <- CreateSeuratObject(
  counts = rna_counts[, val_atac_cells, drop = FALSE],
  assay = "RNA"
)
DefaultAssay(pbmc_rna_val_truth) <- "RNA"
pbmc_rna_val_truth <- NormalizeData(pbmc_rna_val_truth, verbose = FALSE)

true_rna_val <- safe_layer_data(pbmc_rna_val_truth, assay = "RNA", layer = "data")[var_gene, val_atac_cells, drop = FALSE]

cat("True RNA matrix:", dim(true_rna_val), "\n")

# =========================
# 11. T2 evaluation: cross-omics prediction
# =========================
cell_cor <- sapply(val_atac_cells, function(cell) {
  safe_cor(pred_rna_val[, cell], true_rna_val[, cell])
})

gene_cor <- sapply(var_gene, function(g) {
  safe_cor(pred_rna_val[g, ], true_rna_val[g, ])
})

mse <- mean((as.matrix(pred_rna_val) - as.matrix(true_rna_val))^2)

t2_metrics <- data.frame(
  metric = c("cellwise_pearson_mean", "genewise_pearson_mean", "mse"),
  value = c(mean(cell_cor, na.rm = TRUE),
            mean(gene_cor, na.rm = TRUE),
            mse)
)

write.csv(
  t2_metrics,
  file = file.path(outdir, "T2_metrics.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(cell = val_atac_cells, cellwise_pearson = cell_cor),
  file = file.path(outdir, "T2_cellwise_pearson.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(gene = var_gene, genewise_pearson = gene_cor),
  file = file.path(outdir, "T2_genewise_pearson.csv"),
  row.names = FALSE
)

cat("\n===== T2 Metrics =====\n")
print(t2_metrics)

# =========================
# 12. T1 evaluation: embedding-level alignment
# =========================

true_mat <- as.matrix(true_rna_val)
pred_mat <- as.matrix(pred_rna_val)

# 关键修复：给两组细胞不同前缀，避免重复 cell names
colnames(true_mat) <- paste0("true_", colnames(true_mat))
colnames(pred_mat) <- paste0("pred_", colnames(pred_mat))

mix_counts <- cbind(true_mat, pred_mat)

# 再保险检查一次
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
pbmc_mix <- ScaleData(pbmc_mix, features = var_gene, verbose = FALSE)
pbmc_mix <- RunPCA(pbmc_mix, features = var_gene, npcs = min(30, length(var_gene)), verbose = FALSE)

emb <- Embeddings(pbmc_mix[["pca"]])[, 1:2, drop = FALSE]

# 按名字取，避免依赖顺序
true_cells_mix <- paste0("true_", colnames(true_rna_val))
pred_cells_mix <- paste0("pred_", colnames(pred_rna_val))

emb_true <- emb[true_cells_mix, , drop = FALSE]
emb_pred <- emb[pred_cells_mix, , drop = FALSE]

paired_dist <- sqrt(rowSums((emb_true - emb_pred)^2))

t1_metrics <- data.frame(
  metric = c("paired_pca_distance_mean", "paired_pca_distance_median"),
  value = c(mean(paired_dist, na.rm = TRUE),
            median(paired_dist, na.rm = TRUE))
)

write.csv(
  t1_metrics,
  file = file.path(outdir, "T1_metrics.csv"),
  row.names = FALSE
)

cat("\n===== T1 Metrics =====\n")
print(t1_metrics)

# =========================
# 13. Visualization
# =========================
plot_df <- data.frame(
  PC1 = emb[, 1],
  PC2 = emb[, 2],
  type = pbmc_mix$group
)

pdf(file.path(outdir, "T1_T2_scatter_pca12.pdf"), width = 7, height = 6)
plot(
  plot_df$PC1, plot_df$PC2,
  col = ifelse(plot_df$type == "Pred_from_ATAC", "tomato", "steelblue"),
  pch = 16,
  xlab = "PC1", ylab = "PC2",
  main = "Validation: Predicted RNA from ATAC vs True RNA"
)
legend(
  "topright",
  legend = c("Pred_from_ATAC", "True_RNA"),
  col = c("tomato", "steelblue"),
  pch = 16
)
dev.off()

pdf(file.path(outdir, "T2_cellwise_pearson_hist.pdf"), width = 7, height = 5)
hist(
  cell_cor,
  breaks = 30,
  main = "Cell-wise Pearson correlation",
  xlab = "Pearson r",
  col = "grey70",
  border = "white"
)
dev.off()

pdf(file.path(outdir, "T2_genewise_pearson_hist.pdf"), width = 7, height = 5)
hist(
  gene_cor,
  breaks = 30,
  main = "Gene-wise Pearson correlation",
  xlab = "Pearson r",
  col = "grey70",
  border = "white"
)
dev.off()

# =========================
# 14. Save objects
# =========================
saveRDS(pbmc_rna_train,  file.path(outdir, "pbmc_rna_train.rds"))
saveRDS(pbmc_atac_train, file.path(outdir, "pbmc_atac_train.rds"))
saveRDS(pbmc_atac_val,   file.path(outdir, "pbmc_atac_val.rds"))
saveRDS(transfer.anchors.val, file.path(outdir, "transfer_anchors_val.rds"))
saveRDS(imputation_val,  file.path(outdir, "imputation_val.rds"))
saveRDS(pred_rna_val,    file.path(outdir, "pred_rna_val.rds"))
saveRDS(true_rna_val,    file.path(outdir, "true_rna_val.rds"))

split_info <- list(
  train_cells = train_cells,
  val_cells = val_cells,
  train_rna_cells = train_rna_cells,
  train_atac_cells = train_atac_cells,
  val_rna_cells = val_rna_cells,
  val_atac_cells = val_atac_cells,
  anchor_dims = anchor_dims,
  transfer_dims = transfer_dims
)
saveRDS(split_info, file.path(outdir, "split_info.rds"))

# =========================
# 15. Save warnings/session info
# =========================
zz <- file(file.path(outdir, "warnings.txt"), open = "wt")
sink(zz)
print(warnings())
sink()
close(zz)

writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))

cat("\n===== Done =====\n")
cat("T1 metrics saved to:", file.path(outdir, "T1_metrics.csv"), "\n")
cat("T2 metrics saved to:", file.path(outdir, "T2_metrics.csv"), "\n")
cat("Warnings saved to:", file.path(outdir, "warnings.txt"), "\n")


# =========================
# Figure 1. Split summary barplot
# =========================
split_df <- data.frame(
  set = c("Train", "Train", "Validation", "Validation"),
  modality = c("RNA-only", "ATAC-only", "RNA-only", "ATAC-only"),
  count = c(length(train_rna_cells), length(train_atac_cells),
            length(val_rna_cells), length(val_atac_cells))
)

pdf(file.path(outdir, "Fig1_split_summary_barplot.pdf"), width = 7, height = 5)
bp <- barplot(
  height = matrix(split_df$count, nrow = 2, byrow = FALSE),
  beside = TRUE,
  names.arg = c("Train", "Validation"),
  col = c("steelblue", "tomato"),
  ylab = "Number of cells",
  main = "Pseudo-unpaired data split summary"
)
legend("topright", legend = c("RNA-only", "ATAC-only"),
       fill = c("steelblue", "tomato"), bty = "n")
dev.off()

# =========================
# Figure 2. Cell-wise Pearson correlation
# =========================
pdf(file.path(outdir, "Fig2_cellwise_pearson_hist.pdf"), width = 7, height = 5)
hist(
  cell_cor,
  breaks = 30,
  col = "grey70",
  border = "white",
  main = "Distribution of cell-wise Pearson correlation",
  xlab = "Pearson correlation between predicted and true RNA"
)
abline(v = mean(cell_cor, na.rm = TRUE), lwd = 2, lty = 2)
dev.off()


# =========================
# Figure 3. Gene-wise Pearson correlation
# =========================
pdf(file.path(outdir, "Fig3_genewise_pearson_hist.pdf"), width = 7, height = 5)
hist(
  gene_cor,
  breaks = 30,
  col = "grey70",
  border = "white",
  main = "Distribution of gene-wise Pearson correlation",
  xlab = "Pearson correlation across validation cells"
)
abline(v = mean(gene_cor, na.rm = TRUE), lwd = 2, lty = 2)
dev.off()


# =========================
# Figure 4. Global predicted vs true scatter
# =========================
true_vec <- as.vector(as.matrix(true_rna_val))
pred_vec <- as.vector(as.matrix(pred_rna_val))

set.seed(1234)
n_sample <- min(20000, length(true_vec))
idx <- sample(seq_along(true_vec), n_sample)

pdf(file.path(outdir, "Fig4_global_pred_vs_true_scatter.pdf"), width = 6, height = 6)
plot(
  true_vec[idx], pred_vec[idx],
  pch = 16, cex = 0.4,
  col = rgb(0, 0, 0, 0.25),
  xlab = "True RNA expression",
  ylab = "Predicted RNA expression",
  main = "Predicted vs true RNA expression"
)
abline(0, 1, lwd = 2, lty = 2, col = "red")
dev.off()


# =========================
# Figure 5. PCA embedding of true vs predicted RNA
# =========================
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
  main = "PCA of true RNA and predicted RNA"
)
legend(
  "topright",
  legend = c("True RNA", "Predicted from ATAC"),
  col = c("steelblue", "tomato"),
  pch = 16,
  bty = "n"
)
dev.off()


# =========================
# Figure 6. Paired distance distribution
# =========================
pdf(file.path(outdir, "Fig6_paired_distance_hist.pdf"), width = 7, height = 5)
hist(
  paired_dist,
  breaks = 30,
  col = "grey70",
  border = "white",
  main = "Distribution of paired distances in PCA space",
  xlab = "Euclidean distance between true and predicted RNA"
)
abline(v = mean(paired_dist, na.rm = TRUE), lwd = 2, lty = 2)
dev.off()


# =========================
# Figure 7. Heatmap of top well-predicted genes
# =========================
top_n <- 30
top_genes <- names(sort(gene_cor, decreasing = TRUE))[1:min(top_n, sum(!is.na(gene_cor)))]

true_top <- as.matrix(true_rna_val[top_genes, , drop = FALSE])
pred_top <- as.matrix(pred_rna_val[top_genes, , drop = FALSE])

# 每个基因按行标准化，便于比较模式
scale_rows <- function(mat) {
  t(scale(t(mat)))
}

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
  main = "Top well-predicted genes: true vs predicted"
)
dev.off()


# =========================
# Figure 8. Example cells: best / median / worst
# =========================
cell_cor_valid <- cell_cor[!is.na(cell_cor)]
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
    pch = 16, cex = 0.5,
    col = rgb(0, 0, 0, 0.25),
    xlab = "True RNA",
    ylab = "Predicted RNA",
    main = paste0(example_labels[i], " cell\n", cell,
                  "\nr = ", round(cell_cor[cell], 3))
  )
  abline(0, 1, lwd = 2, lty = 2, col = "red")
}
dev.off()

par(mfrow = c(1, 1))

# =========================
# Figure 9. Top and bottom genes by correlation
# =========================
gene_cor_valid <- gene_cor[!is.na(gene_cor)]

top_k <- 15
top_genes_bar <- sort(gene_cor_valid, decreasing = TRUE)[1:top_k]
bottom_genes_bar <- sort(gene_cor_valid, decreasing = FALSE)[1:top_k]

pdf(file.path(outdir, "Fig9_top_bottom_genes_barplot.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2), mar = c(8, 4, 3, 1))

barplot(
  top_genes_bar,
  las = 2,
  main = "Top well-predicted genes",
  ylab = "Gene-wise Pearson r",
  col = "steelblue"
)

barplot(
  bottom_genes_bar,
  las = 2,
  main = "Bottom predicted genes",
  ylab = "Gene-wise Pearson r",
  col = "tomato"
)

dev.off()
par(mfrow = c(1, 1))


# =========================
# Figure 10. Sorted cell-wise correlation
# =========================
cell_cor_sorted <- sort(cell_cor, decreasing = TRUE)

pdf(file.path(outdir, "Fig10_sorted_cellwise_correlation.pdf"), width = 8, height = 5)
plot(
  seq_along(cell_cor_sorted), cell_cor_sorted,
  type = "l", lwd = 2,
  xlab = "Validation cells (sorted)",
  ylab = "Cell-wise Pearson r",
  main = "Cell-wise prediction performance"
)
abline(h = mean(cell_cor, na.rm = TRUE), lty = 2)
dev.off()

# =========================
# UMAP 1. Joint UMAP of true RNA and predicted RNA
# =========================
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

pdf(file.path(outdir, "Fig_umap_joint_true_vs_pred.pdf"), width = 7, height = 6)
plot(
  umap_df$UMAP1, umap_df$UMAP2,
  col = ifelse(umap_df$type == "Pred_from_ATAC", "tomato", "steelblue"),
  pch = 16,
  xlab = "UMAP1", ylab = "UMAP2",
  main = "Joint UMAP of true RNA and predicted RNA"
)
legend(
  "topright",
  legend = c("True RNA", "Predicted from ATAC"),
  col = c("steelblue", "tomato"),
  pch = 16,
  bty = "n"
)
dev.off()


# =========================
# UMAP 2. Separate panels for true and predicted
# =========================
pdf(file.path(outdir, "Fig_umap_true_pred_separate.pdf"), width = 12, height = 5)
par(mfrow = c(1, 2))

idx_true <- umap_df$type == "True_RNA"
plot(
  umap_df$UMAP1[idx_true], umap_df$UMAP2[idx_true],
  col = "steelblue", pch = 16,
  xlab = "UMAP1", ylab = "UMAP2",
  main = "True RNA"
)

idx_pred <- umap_df$type == "Pred_from_ATAC"
plot(
  umap_df$UMAP1[idx_pred], umap_df$UMAP2[idx_pred],
  col = "tomato", pch = 16,
  xlab = "UMAP1", ylab = "UMAP2",
  main = "Predicted RNA from ATAC"
)

dev.off()
par(mfrow = c(1, 1))


# =========================
# UMAP 3. Paired lines between true and predicted
# =========================
true_cells_mix <- paste0("true_", colnames(true_rna_val))
pred_cells_mix <- paste0("pred_", colnames(pred_rna_val))

umap_true <- umap_emb[true_cells_mix, , drop = FALSE]
umap_pred <- umap_emb[pred_cells_mix, , drop = FALSE]

# 只取一部分细胞连线，避免太乱
set.seed(1234)
n_show <- min(200, nrow(umap_true))
show_idx <- sample(seq_len(nrow(umap_true)), n_show)

pdf(file.path(outdir, "Fig_umap_paired_lines.pdf"), width = 7, height = 6)
plot(
  umap_emb[, 1], umap_emb[, 2],
  col = ifelse(pbmc_mix$group == "Pred_from_ATAC", "tomato", "steelblue"),
  pch = 16,
  cex = 0.6,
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



# =========================
# UMAP 4. Color true cells by prediction quality
# =========================
umap_true_df <- data.frame(
  UMAP1 = umap_true[, 1],
  UMAP2 = umap_true[, 2],
  cell = colnames(true_rna_val),
  cell_cor = cell_cor[colnames(true_rna_val)]
)

# 简单颜色映射
cor_vals <- umap_true_df$cell_cor
pal <- colorRampPalette(c("tomato", "gold", "steelblue"))(100)
cor_cut <- cut(cor_vals, breaks = 100, include.lowest = TRUE)
pt_cols <- pal[as.integer(cor_cut)]

pdf(file.path(outdir, "Fig_umap_true_colored_by_cellcor.pdf"), width = 7, height = 6)
plot(
  umap_true_df$UMAP1, umap_true_df$UMAP2,
  col = pt_cols,
  pch = 16,
  xlab = "UMAP1", ylab = "UMAP2",
  main = "True RNA UMAP colored by prediction quality"
)
dev.off()


# =========================
# UMAP 5. Color true cells by paired distance
# =========================
names(paired_dist) <- colnames(true_rna_val)

umap_true_df$paired_dist <- paired_dist[colnames(true_rna_val)]

dist_vals <- umap_true_df$paired_dist
pal2 <- colorRampPalette(c("steelblue", "gold", "tomato"))(100)
dist_cut <- cut(dist_vals, breaks = 100, include.lowest = TRUE)
pt_cols2 <- pal2[as.integer(dist_cut)]

pdf(file.path(outdir, "Fig_umap_true_colored_by_pairedDist.pdf"), width = 7, height = 6)
plot(
  umap_true_df$UMAP1, umap_true_df$UMAP2,
  col = pt_cols2,
  pch = 16,
  xlab = "UMAP1", ylab = "UMAP2",
  main = "True RNA UMAP colored by paired distance"
)
dev.off()




# =========================
# UMAP 6. Highlight best / worst cells
# =========================
cell_cor_valid <- cell_cor[!is.na(cell_cor)]
ordered_cells <- names(sort(cell_cor_valid, decreasing = TRUE))

best_cells <- head(ordered_cells, 20)
worst_cells <- tail(ordered_cells, 20)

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

pdf(file.path(outdir, "Fig_umap_pred_highlight_best_worst.pdf"), width = 7, height = 6)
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

