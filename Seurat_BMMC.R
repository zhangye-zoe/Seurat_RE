library(Seurat)
library(Signac)
library(Matrix)
library(ggplot2)
library(jsonlite)
library(reticulate)
library(GenomicRanges)
library(IRanges)

# =========================
# Python env for reading h5ad
# =========================
# 推荐二选一，只保留一个
# use_condaenv("base", conda = "/opt/anaconda3/bin/conda", required = TRUE)
use_python("/opt/anaconda3/bin/python", required = TRUE)

ad <- import("anndata", convert = FALSE)
sp <- import("scipy.sparse", convert = FALSE)
np <- import("numpy", convert = FALSE)

set.seed(1234)

# =========================
# 0. Parameters
# =========================
python_root_dir <- "data/RNA_ATAC/results_ratio_loop_rna_atac"   # 改成你的 Python 输出根目录
root_outdir <- "results_ratio_loop_seurat_from_python_pmmc"
dir.create(root_outdir, showWarnings = FALSE, recursive = TRUE)

ratio_labels <- c(
  "single_000", "single_020", "single_040",
  "single_060", "single_080", "single_100"
)

n_pcs <- 30
lsi_start_dim <- 2
min_val_query_cells <- 20
min_common_features <- 50

# =========================
# Helper functions
# =========================
`%||%` <- function(a, b) {
  if (!is.null(a)) a else b
}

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

py_to_char_vec <- function(x) {
  out <- tryCatch(py_to_r(x), error = function(e) NULL)
  if (is.null(out)) return(character(0))
  if (is.list(out)) {
    out <- unlist(out, recursive = TRUE, use.names = FALSE)
  }
  out <- as.character(out)
  out[!is.na(out)]
}

py_to_dgC <- function(x) {
  if (py_is_null_xptr(x)) return(NULL)
  
  if (py_has_attr(x, "tocsc")) {
    x_csc <- x$tocsc()
    
    indptr  <- as.integer(py_to_r(x_csc$indptr))
    indices <- as.integer(py_to_r(x_csc$indices))
    data    <- as.numeric(py_to_r(x_csc$data))
    shape   <- as.integer(py_to_r(x_csc$shape))
    
    mat <- new(
      "dgCMatrix",
      p = indptr,
      i = indices,
      x = data,
      Dim = shape
    )
    return(mat)
  }
  
  arr <- py_to_r(x)
  arr <- as.matrix(arr)
  Matrix(arr, sparse = TRUE)
}

# h5ad 读出后统一转成 feature x cell
read_h5ad_matrix <- function(path, prefer = c("counts", "X", "data", "logcounts")) {
  adata <- ad$read_h5ad(path)
  
  chosen <- NULL
  layer_names <- tryCatch(
    py_to_char_vec(adata$layers$keys()),
    error = function(e) character(0)
  )
  
  prefer <- as.character(prefer)
  for (nm in prefer) {
    if (!identical(nm, "X") && nm %in% layer_names) {
      chosen <- nm
      break
    }
  }
  if (is.null(chosen)) {
    chosen <- "X"
  }
  
  raw_mat <- if (chosen == "X") {
    py_to_dgC(adata$X)
  } else {
    py_to_dgC(adata$layers$get(chosen))
  }
  
  # anndata 默认通常是 obs x var = cell x feature
  # 这里统一转成 feature x cell 给 Seurat/Signac
  mat <- Matrix::t(raw_mat)
  
  var_names <- tryCatch(py_to_char_vec(adata$var_names$to_list()), error = function(e) character(0))
  obs_names <- tryCatch(py_to_char_vec(adata$obs_names$to_list()), error = function(e) character(0))
  
  if (length(var_names) == nrow(mat)) {
    rownames(mat) <- make.unique(var_names)
  }
  if (length(obs_names) == ncol(mat)) {
    colnames(mat) <- make.unique(obs_names)
  }
  
  return(as(mat, "dgCMatrix"))
}

read_h5ad_var <- function(path) {
  adata <- ad$read_h5ad(path)
  var <- py_to_r(adata$var)
  var <- as.data.frame(var)
  rn <- tryCatch(py_to_char_vec(adata$var_names$to_list()), error = function(e) character(0))
  if (length(rn) == nrow(var)) rownames(var) <- rn
  var
}

is_peak_format_ok <- function(x) {
  !is.null(x) &&
    length(x) > 0 &&
    all(grepl("^[^:]+:[0-9]+-[0-9]+$", x))
}

standardize_peak_names <- function(x) {
  x <- as.character(x)
  
  idx_dash <- grepl("^[^-:]+-[0-9]+-[0-9]+$", x)
  x[idx_dash] <- sub("^([^-:]+)-([0-9]+)-([0-9]+)$", "\\1:\\2-\\3", x[idx_dash])
  
  idx_us <- grepl("^[^_:]+_[0-9]+_[0-9]+$", x)
  x[idx_us] <- sub("^([^_:]+)_([0-9]+)_([0-9]+)$", "\\1:\\2-\\3", x[idx_us])
  
  x
}

build_peak_ranges_from_var <- function(var_df) {
  candidate_sets <- list(
    c("chrom", "start", "end"),
    c("chr", "start", "end"),
    c("chromosome", "start", "end"),
    c("seqnames", "start", "end")
  )
  
  for (cols in candidate_sets) {
    if (all(cols %in% colnames(var_df))) {
      chr <- as.character(var_df[[cols[1]]])
      st  <- suppressWarnings(as.integer(var_df[[cols[2]]]))
      en  <- suppressWarnings(as.integer(var_df[[cols[3]]]))
      
      ok <- !is.na(chr) & !is.na(st) & !is.na(en)
      if (sum(ok) == length(chr)) {
        gr <- GRanges(
          seqnames = chr,
          ranges = IRanges(start = st, end = en)
        )
        return(gr)
      }
    }
  }
  
  NULL
}

prepare_atac_input <- function(path, mat) {
  var_df <- tryCatch(read_h5ad_var(path), error = function(e) NULL)
  peak_ranges <- NULL
  
  if (!is.null(rownames(mat))) {
    rn2 <- standardize_peak_names(rownames(mat))
    if (length(rn2) == nrow(mat)) {
      rownames(mat) <- make.unique(rn2)
    }
  }
  
  if (is_peak_format_ok(rownames(mat))) {
    return(list(mat = mat, ranges = NULL, mode = "sep"))
  }
  
  if (!is.null(var_df) && nrow(var_df) == nrow(mat)) {
    peak_ranges <- build_peak_ranges_from_var(var_df)
    if (!is.null(peak_ranges)) {
      peak_names <- paste0(
        as.character(seqnames(peak_ranges)),
        ":",
        start(peak_ranges),
        "-",
        end(peak_ranges)
      )
      rownames(mat) <- make.unique(peak_names)
      return(list(mat = mat, ranges = peak_ranges, mode = "ranges"))
    }
  }
  
  if (!is.null(var_df) && nrow(var_df) == nrow(mat)) {
    rn_var <- standardize_peak_names(rownames(var_df))
    if (length(rn_var) == nrow(mat)) {
      rownames(mat) <- make.unique(rn_var)
      if (is_peak_format_ok(rownames(mat))) {
        return(list(mat = mat, ranges = NULL, mode = "sep"))
      }
    }
  }
  
  return(list(mat = mat, ranges = NULL, mode = "fail"))
}

# =========================
# 1. Loop over ratio directories
# =========================
all_summary <- list()

for (ratio_label in ratio_labels) {
  
  ratio_dir <- file.path(python_root_dir, ratio_label)
  outdir <- file.path(root_outdir, ratio_label)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  cat("\n=============================\n")
  cat("Running ratio:", ratio_label, "\n")
  cat("Input dir:", ratio_dir, "\n")
  cat("Output dir:", outdir, "\n")
  cat("=============================\n")
  
  train_rna_ref_path     <- file.path(ratio_dir, "train_rna_ref.h5ad")
  val_query_atac_path    <- file.path(ratio_dir, "val_query_atac.h5ad")
  val_true_rna_path      <- file.path(ratio_dir, "val_true_rna.h5ad")
  val_atac_activity_path <- file.path(ratio_dir, "val_atac_activity.h5ad")
  split_info_path        <- file.path(ratio_dir, "split_info.json")
  
  required_files <- c(
    train_rna_ref_path,
    val_query_atac_path,
    val_true_rna_path,
    val_atac_activity_path,
    split_info_path
  )
  
  if (!all(file.exists(required_files))) {
    warning("Missing required files for ", ratio_label, ". Skipping.")
    print(required_files[!file.exists(required_files)])
    next
  }
  
  split_info <- jsonlite::fromJSON(split_info_path)
  single_frac <- split_info$single_frac %||% NA_real_
  
  train_rna_counts    <- read_h5ad_matrix(train_rna_ref_path, prefer = c("counts", "X", "data"))
  val_atac_counts     <- read_h5ad_matrix(val_query_atac_path, prefer = c("counts", "X", "data"))
  val_true_rna_counts <- read_h5ad_matrix(val_true_rna_path, prefer = c("counts", "X", "data"))
  val_activity_counts <- read_h5ad_matrix(val_atac_activity_path, prefer = c("counts", "X", "data"))
  
  atac_info <- prepare_atac_input(val_query_atac_path, val_atac_counts)
  val_atac_counts <- atac_info$mat
  peak_ranges <- atac_info$ranges
  
  cat("train_rna_counts:", dim(train_rna_counts), "\n")
  cat("val_atac_counts:", dim(val_atac_counts), "\n")
  cat("val_true_rna_counts:", dim(val_true_rna_counts), "\n")
  cat("val_activity_counts:", dim(val_activity_counts), "\n")
  cat("ATAC input mode:", atac_info$mode, "\n")
  cat("ATAC feature examples:\n")
  print(head(rownames(val_atac_counts)))
  
  if (ncol(val_atac_counts) < min_val_query_cells) {
    warning("Too few validation ATAC query cells. Skipping ratio: ", ratio_label)
    next
  }
  
  if (atac_info$mode == "fail") {
    warning("Cannot parse ATAC peak coordinates for ", ratio_label, ". Skipping this ratio.")
    next
  }
  
  pbmc_rna_train <- CreateSeuratObject(
    counts = train_rna_counts,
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
  
  if (!is.null(peak_ranges)) {
    atac_assay <- CreateChromatinAssay(
      counts = val_atac_counts,
      ranges = peak_ranges
    )
  } else {
    atac_assay <- CreateChromatinAssay(
      counts = val_atac_counts,
      sep = c(":", "-")
    )
  }
  
  pbmc_atac_val <- CreateSeuratObject(
    counts = atac_assay,
    assay = "ATAC"
  )
  
  DefaultAssay(pbmc_atac_val) <- "ATAC"
  pbmc_atac_val <- RunTFIDF(pbmc_atac_val)
  pbmc_atac_val <- FindTopFeatures(pbmc_atac_val, min.cutoff = "q0")
  pbmc_atac_val <- RunSVD(pbmc_atac_val, verbose = FALSE)
  
  common_cells_activity <- intersect(colnames(pbmc_atac_val), colnames(val_activity_counts))
  pbmc_atac_val <- subset(pbmc_atac_val, cells = common_cells_activity)
  val_activity_counts <- val_activity_counts[, common_cells_activity, drop = FALSE]
  
  common_activity_features <- intersect(rownames(val_activity_counts), var_gene)
  val_activity_counts <- val_activity_counts[common_activity_features, colnames(pbmc_atac_val), drop = FALSE]
  
  pbmc_atac_val[["ACTIVITY"]] <- CreateAssayObject(counts = val_activity_counts)
  DefaultAssay(pbmc_atac_val) <- "ACTIVITY"
  pbmc_atac_val <- NormalizeData(pbmc_atac_val, verbose = FALSE)
  pbmc_atac_val <- ScaleData(
    pbmc_atac_val,
    features = rownames(pbmc_atac_val[["ACTIVITY"]]),
    verbose = FALSE
  )
  
  n_lsi_val <- ncol(Embeddings(pbmc_atac_val[["lsi"]]))
  if (n_lsi_val < lsi_start_dim) {
    warning("Insufficient LSI dims. Skipping ratio: ", ratio_label)
    next
  }
  transfer_dims <- lsi_start_dim:min(n_pcs, n_lsi_val)
  
  cat("Available LSI dims in ATAC val:", n_lsi_val, "\n")
  cat("Anchor dims used:", paste(range(anchor_dims), collapse = ":"), "\n")
  cat("TransferData dims used:", paste(range(transfer_dims), collapse = ":"), "\n")
  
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
  
  pbmc_true_rna_val <- CreateSeuratObject(
    counts = val_true_rna_counts,
    assay = "RNA"
  )
  DefaultAssay(pbmc_true_rna_val) <- "RNA"
  pbmc_true_rna_val <- NormalizeData(pbmc_true_rna_val, verbose = FALSE)
  
  true_rna_val_raw <- safe_layer_data(
    pbmc_true_rna_val,
    assay = "RNA",
    layer = "data"
  )
  
  atac_activity_val_raw <- safe_layer_data(
    pbmc_atac_val, assay = "ACTIVITY", layer = "data"
  )
  
  common_features <- get_common_names(
    var_gene,
    rownames(refdata_train),
    rownames(pred_rna_val_raw),
    rownames(true_rna_val_raw),
    rownames(atac_activity_val_raw)
  )
  
  common_query_cells <- get_common_names(
    colnames(pred_rna_val_raw),
    colnames(true_rna_val_raw),
    colnames(atac_activity_val_raw)
  )
  
  cat("Common features used:", length(common_features), "\n")
  cat("Common query cells used:", length(common_query_cells), "\n")
  
  if (length(common_features) < min_common_features) {
    warning("Too few common features. Skipping ratio: ", ratio_label)
    next
  }
  if (length(common_query_cells) < min_val_query_cells) {
    warning("Too few common query cells after intersect. Skipping ratio: ", ratio_label)
    next
  }
  
  pred_rna_val <- pred_rna_val_raw[common_features, common_query_cells, drop = FALSE]
  true_rna_val <- true_rna_val_raw[common_features, common_query_cells, drop = FALSE]
  atac_activity_val <- atac_activity_val_raw[common_features, common_query_cells, drop = FALSE]
  
  cat("Predicted RNA matrix:", dim(pred_rna_val), "\n")
  cat("True RNA matrix:", dim(true_rna_val), "\n")
  cat("ATAC activity matrix:", dim(atac_activity_val), "\n")
  
  pred_mat <- as.matrix(pred_rna_val)
  true_mat <- as.matrix(true_rna_val)
  
  cell_cor <- sapply(common_query_cells, function(cell) {
    safe_cor(pred_mat[, cell], true_mat[, cell])
  })
  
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
    warning("PCA dimension < 2. Skipping ratio: ", ratio_label)
    next
  }
  
  use_dims <- 1:min(30, ncol(emb))
  emb <- emb[, use_dims, drop = FALSE]
  
  true_cells_mix <- paste0("true_", colnames(true_rna_val))
  pred_cells_mix <- paste0("pred_", colnames(pred_rna_val))
  
  emb_true <- emb[true_cells_mix, , drop = FALSE]
  emb_pred <- emb[pred_cells_mix, , drop = FALSE]
  
  dist_mat <- as.matrix(dist(rbind(emb_true, emb_pred)))
  nq <- nrow(emb_true)
  cross_dist <- dist_mat[1:nq, (nq + 1):(2 * nq), drop = FALSE]
  
  diag_dist <- diag(cross_dist)
  paired_dist <- as.numeric(diag_dist)
  names(paired_dist) <- common_query_cells
  
  foscttm_each <- sapply(seq_len(nq), function(i) {
    mean(cross_dist[i, ] < paired_dist[i])
  })
  names(foscttm_each) <- common_query_cells
  
  top1_acc  <- hit_at_k(cross_dist, k = 1)
  top5_acc  <- hit_at_k(cross_dist, k = 5)
  top10_acc <- hit_at_k(cross_dist, k = 10)
  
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
  
  train_paired_cells    <- split_info$train_paired_cells %||% character(0)
  train_rna_only_cells  <- split_info$train_rna_only_cells %||% character(0)
  train_atac_only_cells <- split_info$train_atac_only_cells %||% character(0)
  val_paired_cells      <- split_info$val_paired_cells %||% character(0)
  val_rna_only_cells    <- split_info$val_rna_only_cells %||% character(0)
  val_atac_only_cells   <- split_info$val_atac_only_cells %||% character(0)
  
  split_counts <- c(
    length(train_paired_cells), length(train_rna_only_cells), length(train_atac_only_cells),
    length(val_paired_cells), length(val_rna_only_cells), length(val_atac_only_cells)
  )
  names(split_counts) <- c(
    "train_paired", "train_rna_only", "train_atac_only",
    "val_paired", "val_rna_only", "val_atac_only"
  )
  
  ratio_pct <- ifelse(is.na(single_frac), ratio_label, paste0(round(single_frac * 100), "%"))
  
  pdf(file.path(outdir, "Fig1_split_summary_barplot.pdf"), width = 8, height = 5)
  barplot(
    split_counts,
    las = 2,
    col = "grey70",
    main = paste0("Split summary: ", ratio_pct, " single"),
    ylab = "Number of cells"
  )
  dev.off()
  
  pdf(file.path(outdir, "Fig2_cellwise_pearson_hist.pdf"), width = 7, height = 5)
  hist(
    cell_cor, breaks = 30, col = "grey70", border = "white",
    main = paste0("Cell-wise Pearson (", ratio_pct, " single)"),
    xlab = "Pearson r"
  )
  abline(v = mean(cell_cor, na.rm = TRUE), lwd = 2, lty = 2)
  dev.off()
  
  pdf(file.path(outdir, "Fig3_genewise_pearson_hist.pdf"), width = 7, height = 5)
  hist(
    gene_cor, breaks = 30, col = "grey70", border = "white",
    main = paste0("Gene-wise Pearson (", ratio_pct, " single)"),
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
    main = paste0("Predicted vs true (", ratio_pct, " single)")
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
    main = paste0("PCA: true vs predicted (", ratio_pct, " single)")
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
    main = paste0("Paired distance in PCA (", ratio_pct, " single)"),
    xlab = "Euclidean distance"
  )
  abline(v = mean(paired_dist, na.rm = TRUE), lwd = 2, lty = 2)
  dev.off()
  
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
      main = paste0("Top predicted genes (", ratio_pct, " single)")
    )
    dev.off()
  }
  
  cell_cor_valid <- cell_cor[!is.na(cell_cor)]
  if (length(cell_cor_valid) >= 3) {
    ordered_cells <- names(sort(cell_cor_valid, decreasing = TRUE))
    best_cell <- ordered_cells[1]
    worst_cell <- ordered_cells[length(ordered_cells)]
    median_cell <- ordered_cells[round(length(cell_cor_valid) / 2)]
    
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
    main = paste0("Cell-wise performance (", ratio_pct, " single)")
  )
  abline(h = mean(cell_cor, na.rm = TRUE), lty = 2)
  dev.off()
  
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
    main = paste0("UMAP: true vs predicted (", ratio_pct, " single)")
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
  
  rna_data <- as.matrix(true_rna_val)
  atac_data <- as.matrix(pred_rna_val)
  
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
      ggtitle(paste0("Co-embedding UMAP: RNA vs ATAC-imputed RNA (", ratio_pct, " single)"))
  )
  dev.off()
  
  pdf(file.path(outdir, "Fig18_coembed_umap_split.pdf"), width = 12, height = 5)
  print(
    DimPlot(coembed, group.by = "modality", split.by = "modality", pt.size = 1, ncol = 2) +
      ggtitle(paste0("Co-embedding UMAP split: RNA vs ATAC-imputed RNA (", ratio_pct, " single)"))
  )
  dev.off()
  
  saveRDS(pbmc_rna_train, file.path(outdir, "pbmc_rna_train.rds"))
  saveRDS(pbmc_atac_val, file.path(outdir, "pbmc_atac_val.rds"))
  saveRDS(transfer.anchors.val, file.path(outdir, "transfer_anchors_val.rds"))
  saveRDS(imputation_val, file.path(outdir, "imputation_val.rds"))
  saveRDS(pred_rna_val, file.path(outdir, "pred_rna_val.rds"))
  saveRDS(true_rna_val, file.path(outdir, "true_rna_val.rds"))
  saveRDS(atac_activity_val, file.path(outdir, "atac_activity_val.rds"))
  saveRDS(pbmc_mix, file.path(outdir, "pbmc_mix.rds"))
  saveRDS(coembed, file.path(outdir, "coembed.rds"))
  saveRDS(split_info, file.path(outdir, "split_info_from_python.rds"))
  
  save_warnings(file.path(outdir, "warnings.txt"))
  writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
  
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
    rmse = rmse,
    paired_pca_distance_mean = mean(paired_dist, na.rm = TRUE),
    paired_pca_distance_median = median(paired_dist, na.rm = TRUE),
    foscttm = mean(foscttm_each, na.rm = TRUE),
    top1_acc = top1_acc,
    top5_acc = top5_acc,
    top10_acc = top10_acc
  )
  
  cat("\n===== Finished ratio:", ratio_label, "=====\n")
}

# =========================
# 2. Save overall summary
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