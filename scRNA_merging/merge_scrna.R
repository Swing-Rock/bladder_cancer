# merge_scrna.R
# -----------------------------------------------------------------------------
# Merges every QC'd scRNA-seq sample in this folder into one Seurat object,
# then: UMAP coloured by dataset -> Harmony batch correction -> UMAP again.
#
#   Rscript merge_scrna.R
#
# Environment variables (all optional):
#   MERGE_BATCH=patient_uid metadata column Harmony corrects for (default: patient_uid;
#                           "dataset" or "sample" also work)
#   MERGE_EXCLUDE=GSE145281 datasets to leave out, comma-separated (default GSE145281, a PBMC
#                           dataset); MERGE_EXCLUDE="" merges everything
#   MERGE_EXCLUDE_SAMPLES=^dryad/PBMC  single samples to leave out: regular expressions on
#                           "<dataset>/<sample>", comma-separated (default: dryad's 4 PBMC samples);
#                           "" keeps every sample
#   USE_ANNOTATION=GSE222315  old-layout datasets taken from their annotation objects (all
#                           annotated cells) instead of the local QC objects; "" = use the QC objects
#   MERGE_TEST=1           quick test: 1-2 samples per dataset, 400 cells each, written to _merged_scRNA_test/
#
# What it does
#   * Input: the QC result of each sample (cells that passed QC, raw counts).
#       new layout: <dataset>/qc_output/<DS>/<sample>/<sample>.rds, or the QC output copied
#                   straight into the dataset folder: <dataset>/summary.csv + <dataset>/<sample>/<sample>.rds
#       old layout: <dataset>/qc output*/<sample>/<sample>_qc.rds
#     Datasets in USE_ANNOTATION (default GSE222315) are read from their annotation
#     objects instead, annotations/<sample>/<sample>.rds, with every annotated cell.
#     For other old-layout datasets: if a sample has no QC object, its counts come from
#     the annotation object, keeping only the cells the local QC kept
#     (cell_qc_metadata.csv); the same fallback is used when a QC object can't be read.
#     Xenium and bulk datasets are skipped.
#     samples_merged.csv records which source each sample came from.
#   * Barcodes: every cell is named <sample>_<barcode> (prefix added if missing) and
#     must be unique across all datasets.
#   * Genes: every feature is mapped to one Ensembl gene ID (org.Hs.eg.db):
#       ENSG IDs kept as is -> current HGNC symbol -> old HGNC alias (only if it points
#       to one gene) -> Seurat's make.unique copies ("TBCE.1") folded into their symbol.
#     Features that map to the same Ensembl ID within a sample are summed. Names with no
#     Ensembl match (mostly old clone-based lncRNA names) are kept under their own name.
#     See gene_mapping.csv.
#   * Counts are stored on disk with BPCells (counts_bpcells/), so the ~9 GB matrix
#     never has to fit in memory. Keep that folder next to the .rds: the object
#     reads its counts from there.
#   * Variable genes: top 2,000 by dispersion within each dataset, combined across
#     datasets, using only genes measured in every dataset (mito genes excluded).
#   * PCA (50 PCs) on the scaled variable genes; Harmony (per patient) and UMAP use PCs 1-30.
#   * Patient IDs missing from the QC objects, and per-sample metadata (sample_description,
#     enrichment, disease_stage, grade, age, sex, treatment), come from samples_metadata.csv in this
#     folder; patient_uid = <dataset>_<patient> is unique.
#   * Old cell labels are carried over as prior_cell_label / prior_cell_lineage /
#     prior_cnv_status, only to judge the integration; cells will be re-annotated.
#
# Output: _merged_scRNA/
#   scRNA_merged_harmony.rds   Seurat object (counts on disk, lazy log-normalised data,
#                              pca, harmony, umap_unintegrated, umap_harmony)
#   counts_bpcells/            on-disk count matrix used by the object
#   cell_metadata.csv, gene_mapping.csv, samples_merged.csv, variable_genes.csv, merge_log.txt
#   01_umap_unintegrated_by_dataset.png, 02_umap_harmony_by_dataset.png,
#   03_umap_before_after_by_dataset.png, 04_umap_before_after_by_prior_lineage.png,
#   05_pca_variance_explained.png (+ pca_variance_explained.csv)
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table); library(Matrix); library(BPCells); library(Seurat)
  library(AnnotationDbi); library(org.Hs.eg.db); library(harmony)
  library(ggplot2); library(patchwork)
})
options(Seurat.object.assay.version = "v5", future.globals.maxSize = 8 * 1024^3)

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
root <- normalizePath(root, winslash = "/")
# dataset folders live in _datasets/ (or directly next to this script in the older layout)
data_root <- if (dir.exists(file.path(root, "_datasets"))) file.path(root, "_datasets") else root
TEST  <- nzchar(Sys.getenv("MERGE_TEST"))
# Harmony batch: patient (dataset_patient, unique across datasets). Patients sit inside
# datasets, so this also removes dataset-level differences.
BATCH <- Sys.getenv("MERGE_BATCH", "patient_uid")
# Datasets left out of the merge (comma-separated). GSE145281 is PBMCs, not bladder tissue.
EXCLUDE <- trimws(strsplit(Sys.getenv("MERGE_EXCLUDE", "GSE145281"), ",")[[1]])
# Single samples left out: regular expressions matched against "<dataset>/<sample>" (comma-separated).
# Default: dryad's PBMC samples (blood, not bladder tissue).
EXCLUDE_SMP <- trimws(strsplit(Sys.getenv("MERGE_EXCLUDE_SAMPLES", "^dryad/PBMC"), ",")[[1]])
EXCLUDE_SMP <- EXCLUDE_SMP[nzchar(EXCLUDE_SMP)]
# Old-layout datasets whose cells come from the annotation objects (annotations/<sample>/<sample>.rds,
# every annotated cell) instead of the local QC objects. GSE222315: its local QC run and the
# annotation run were separate QC runs, and the annotation run is the one used.
USE_ANN <- trimws(strsplit(Sys.getenv("USE_ANNOTATION", "GSE222315"), ",")[[1]])
N_HVG <- 2000; N_PCS <- 50; DIMS <- 1:30
THREADS <- max(1, min(12, parallel::detectCores() - 2))

out     <- file.path(root, if (TEST) "_merged_scRNA_test" else "_merged_scRNA")
tmp_dir <- file.path(out, "tmp_samples")
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out, "merge_log.txt")
say <- function(...) {
  msg <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
  message(msg); cat(msg, "\n", file = log_file, append = TRUE)
}
cat(sprintf("==== %s  merge_scrna.R  batch=%s%s ====\n", Sys.time(), BATCH, if (TEST) "  TEST" else ""),
    file = log_file, append = TRUE)

# ---- 1. which samples ------------------------------------------------------
fread_ok <- function(f) if (file.exists(f)) fread(f, showProgress = FALSE) else NULL
manifest <- list()
for (ds_dir in list.dirs(data_root, recursive = FALSE)) {
  ds <- basename(ds_dir)
  if (grepl("^[_.]", ds)) next
  if (ds %in% EXCLUDE) { say("Excluding dataset ", ds, " (MERGE_EXCLUDE)"); next }
  # new layout: the QC output folder is <dataset>/qc_output/, or the dataset folder itself
  # when the QC output was copied in directly (summary.csv next to the sample folders)
  qc_root <- if (file.exists(file.path(ds_dir, "qc_output", "summary.csv"))) file.path(ds_dir, "qc_output") else ds_dir
  new_sum <- file.path(qc_root, "summary.csv")
  qc_dirs <- list.dirs(ds_dir, recursive = FALSE)
  qc_dirs <- qc_dirs[grepl("^qc.?outputs?( |$)", basename(qc_dirs), ignore.case = TRUE) &
                       file.exists(file.path(qc_dirs, "all_samples_summary.csv"))]
  s <- fread_ok(new_sum)
  if (!is.null(s) && "cells_kept" %in% names(s)) {                       # new layout
    for (i in seq_len(nrow(s))) {
      sid <- s$sample_id[i]
      hit <- list.files(qc_root, pattern = paste0("^", sid, "\\.rds$"),
                        recursive = TRUE, full.names = TRUE)
      hit <- hit[!grepl("working_files", hit)]
      manifest[[length(manifest) + 1]] <- data.table(
        dataset = ds, sample = sid, status = if ("status" %in% names(s)) s$status[i] else "ok",
        rds = if (length(hit)) hit[1] else NA_character_, source = "QC object",
        keep_table = NA_character_,
        ann_csv = sub("\\.rds$", "_cells.csv", if (length(hit)) hit[1] else ""),
        fallback_rds = NA_character_, fallback_keep = NA_character_)
    }
  } else if (length(qc_dirs)) {                                          # old layout
    qd <- qc_dirs[1]
    s <- fread(file.path(qd, "all_samples_summary.csv"))
    for (i in seq_len(nrow(s))) {
      sid <- s$sample[i]
      qc_rds  <- file.path(qd, sid, paste0(sid, "_qc.rds"))
      ann_rds <- file.path(ds_dir, "annotations", sid, paste0(sid, ".rds"))
      if (ds %in% USE_ANN) {                                             # annotation objects, all cells
        manifest[[length(manifest) + 1]] <- data.table(
          dataset = ds, sample = sid, status = if ("status" %in% names(s)) s$status[i] else "ok",
          rds = if (file.exists(ann_rds)) ann_rds else NA_character_, source = "annotation object",
          keep_table = NA_character_,
          ann_csv = file.path(ds_dir, "annotations", sid, paste0(sid, "_cells.csv")),
          fallback_rds = NA_character_, fallback_keep = NA_character_)
        next
      }
      use_qc  <- file.exists(qc_rds)
      manifest[[length(manifest) + 1]] <- data.table(
        dataset = ds, sample = sid, status = if ("status" %in% names(s)) s$status[i] else "ok",
        rds = if (use_qc) qc_rds else if (file.exists(ann_rds)) ann_rds else NA_character_,
        source = if (use_qc) "QC object" else "annotation object, cells subset to local QC",
        keep_table = if (use_qc) NA_character_ else file.path(qd, "cell_qc_metadata.csv"),
        ann_csv = file.path(ds_dir, "annotations", sid, paste0(sid, "_cells.csv")),
        # used if the QC object turns out to be unreadable (e.g. truncated by a sync)
        fallback_rds = if (use_qc && file.exists(ann_rds)) ann_rds else NA_character_,
        fallback_keep = file.path(qd, "cell_qc_metadata.csv"))
    }
  }
}
manifest <- rbindlist(manifest)
bad <- manifest[status != "ok" | is.na(rds)]
if (nrow(bad)) say("Skipping ", nrow(bad), " samples (status not ok or no object): ",
                   paste(bad$sample, collapse = ", "))
manifest <- manifest[status == "ok" & !is.na(rds)]
if (length(EXCLUDE_SMP)) {
  drop <- Reduce(`|`, lapply(EXCLUDE_SMP, grepl, x = paste0(manifest$dataset, "/", manifest$sample)))
  if (any(drop)) say("Excluding ", sum(drop), " samples (MERGE_EXCLUDE_SAMPLES): ",
                     paste(manifest[drop, paste0(dataset, "/", sample)], collapse = ", "))
  manifest <- manifest[!drop]
}
if (anyDuplicated(manifest$sample)) stop("Sample IDs are not unique across datasets: ",
                                         paste(manifest$sample[duplicated(manifest$sample)], collapse = ", "))
if (TEST) manifest <- manifest[, .SD[unique(na.omit(c(1L, which(source != "QC object")[1])))], by = dataset]
say(nrow(manifest), " samples from ", uniqueN(manifest$dataset), " datasets: ",
    paste(manifest[, .N, by = dataset][, paste0(dataset, " (", N, ")")], collapse = ", "))

# ---- 2. gene ID mapping ------------------------------------------------------
say("Loading gene annotation (org.Hs.eg.db)")
q <- function(keys, col, keytype)
  as.data.table(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys, col, keytype)))
sym2ens <- q(keys(org.Hs.eg.db, "SYMBOL"), "ENSEMBL", "SYMBOL")[!is.na(ENSEMBL), .(ENSEMBL = min(ENSEMBL)), by = SYMBOL]
alias   <- q(keys(org.Hs.eg.db, "ALIAS"), "SYMBOL", "ALIAS")[, .(n = uniqueN(SYMBOL), SYMBOL = SYMBOL[1]), by = ALIAS][n == 1]
ens2sym <- q(keys(org.Hs.eg.db, "ENSEMBL"), "SYMBOL", "ENSEMBL")[, .(SYMBOL = SYMBOL[1]), by = ENSEMBL]
# When a symbol has several Ensembl IDs (alt haplotypes etc.), the lowest-numbered one
# (the primary-assembly gene) is used.

map_genes <- function(x) {
  id <- rep(NA_character_, length(x)); how <- rep("unmapped (kept name)", length(x))
  e <- grepl("^ENSG[0-9]{11}", x); id[e] <- sub("\\.[0-9]+$", "", x[e]); how[e] <- "Ensembl ID"
  i <- which(is.na(id)); m <- sym2ens$ENSEMBL[match(x[i], sym2ens$SYMBOL)]
  id[i] <- m; how[i[!is.na(m)]] <- "current symbol"
  i <- which(is.na(id)); cur <- alias$SYMBOL[match(x[i], alias$ALIAS)]
  m <- sym2ens$ENSEMBL[match(cur, sym2ens$SYMBOL)]
  id[i] <- m; how[i[!is.na(m)]] <- "old alias -> current symbol"
  i <- which(is.na(id) & grepl("\\.[0-9]+$", x)); base <- sub("\\.[0-9]+$", "", x[i])
  m <- sym2ens$ENSEMBL[match(base, sym2ens$SYMBOL)]
  id[i] <- m; how[i[!is.na(m)]] <- "duplicate copy (.N) of symbol"
  u <- is.na(id); id[u] <- x[u]
  data.table(original = x, id = id, how = how)
}

# ---- 3. per sample: map genes, rename cells, write counts to disk ------------
first_col <- function(md, col) if (col %in% names(md)) md[[col]] else rep(NA, nrow(md))
for (k in seq_len(nrow(manifest))) {
  r <- manifest[k]
  mat_dir <- file.path(tmp_dir, r$sample); meta_rds <- file.path(tmp_dir, paste0(r$sample, ".meta.rds"))
  if (file.exists(meta_rds) && dir.exists(mat_dir)) { say(sprintf("[%d/%d] %s already done", k, nrow(manifest), r$sample)); next }
  keep_table <- r$keep_table; source <- r$source
  o <- tryCatch(readRDS(r$rds), error = function(e) e)
  if (inherits(o, "error")) {
    if (is.na(r$fallback_rds)) stop(r$sample, ": cannot read ", r$rds, " (", conditionMessage(o), ") and no fallback")
    say(sprintf("    %s: QC object unreadable (%s) -> using the annotation object, cells subset to local QC",
                r$sample, conditionMessage(o)))
    o <- readRDS(r$fallback_rds)
    keep_table <- r$fallback_keep
    source <- "annotation object (QC object unreadable), cells subset to local QC"
  }
  cnt <- LayerData(o, assay = "RNA", layer = "counts")
  md  <- o[[]]
  rm(o); invisible(gc(verbose = FALSE))
  if (!inherits(cnt, "dgCMatrix")) cnt <- as(cnt, "dgCMatrix")
  md <- md[colnames(cnt), , drop = FALSE]

  if (!is.na(keep_table)) {            # annotation object: keep only cells the local QC kept
    kt <- fread(keep_table, select = c("cell", "sample", "keep"))[sample == r$sample & keep %in% c(TRUE, "TRUE")]
    sel <- colnames(cnt) %in% kt$cell
    say(sprintf("    %s: %d of %d annotated cells were kept by the local QC (%d locally kept cells not in this object)",
                r$sample, sum(sel), ncol(cnt), nrow(kt) - sum(sel)))
    cnt <- cnt[, sel, drop = FALSE]; md <- md[sel, , drop = FALSE]
  }
  if (TEST && ncol(cnt) > 400) { set.seed(1); keep_i <- sort(sample(ncol(cnt), 400)); cnt <- cnt[, keep_i]; md <- md[keep_i, , drop = FALSE] }

  mp <- map_genes(rownames(cnt))
  ids <- unique(mp$id)
  if (length(ids) < nrow(cnt)) {
    P <- sparseMatrix(i = match(mp$id, ids), j = seq_len(nrow(mp)), x = 1, dims = c(length(ids), nrow(mp)))
    cnt <- as(P %*% cnt, "CsparseMatrix")
  }
  rownames(cnt) <- ids

  old <- colnames(cnt)
  new <- ifelse(startsWith(old, paste0(r$sample, "_")), old, paste0(r$sample, "_", old))
  colnames(cnt) <- new

  meta <- data.table(cell = new, orig_barcode = old, dataset = r$dataset, sample = r$sample,
                     patient = as.character(first_col(md, "patient")),
                     percent.mt = first_col(md, "percent.mt"),
                     scDblFinder.score = first_col(md, "scDblFinder.score"),
                     decontX_contamination = first_col(md, "decontX_contamination"),
                     prior_cell_label = as.character(first_col(md, "cell_label")),
                     prior_cell_lineage = as.character(first_col(md, "cell_lineage")),
                     prior_cnv_status = as.character(first_col(md, "cnv_status")))
  if (all(is.na(meta$prior_cell_label)) && file.exists(r$ann_csv)) {   # old layout: labels live in annotations/
    a <- as.data.frame(fread(r$ann_csv))
    j <- match(meta$orig_barcode, a$cell)
    meta[, `:=`(prior_cell_label   = as.character(first_col(a, "cell_label")[j]),
                prior_cell_lineage = as.character(first_col(a, "cell_lineage")[j]),
                prior_cnv_status   = as.character(first_col(a, "cnv_status")[j]))]
  }

  bp <- convert_matrix_type(as(cnt, "IterableMatrix"), "uint32_t")
  write_matrix_dir(bp, mat_dir, overwrite = TRUE)
  saveRDS(list(meta = meta, mapping = mp[, dataset := r$dataset], source = source), meta_rds)
  say(sprintf("[%d/%d] %s/%s: %d cells, %d features -> %d genes (%s)", k, nrow(manifest), r$dataset, r$sample,
              ncol(cnt), nrow(mp), length(ids), source))
  suppressWarnings(rm(cnt, bp, md, mp, P)); invisible(gc(verbose = FALSE))
}

# ---- 4. combine into one on-disk matrix (union of genes) ---------------------
parts <- lapply(manifest$sample, function(s) readRDS(file.path(tmp_dir, paste0(s, ".meta.rds"))))
meta <- rbindlist(lapply(parts, `[[`, "meta"), fill = TRUE)
manifest[, source := vapply(parts, function(p) if (is.null(p$source)) "QC object" else p$source, "")]
manifest[, cells := vapply(parts, function(p) nrow(p$meta), 0L)]
fwrite(manifest[, .(dataset, sample, cells, source, rds = fifelse(grepl("unreadable", source), fallback_rds, rds))],
       file.path(out, "samples_merged.csv"))
if (anyDuplicated(meta$cell)) stop("Cell names are not unique after prefixing")
mapping <- unique(rbindlist(lapply(parts, `[[`, "mapping")))
counts_dir <- file.path(out, "counts_bpcells")

mats <- lapply(manifest$sample, function(s) open_matrix_dir(file.path(tmp_dir, s)))
genes_by_ds <- lapply(split(seq_along(mats), manifest$dataset), function(ix) unique(unlist(lapply(mats[ix], rownames))))
all_genes <- sort(unique(unlist(genes_by_ds)))
shared    <- Reduce(intersect, genes_by_ds)

if (!dir.exists(counts_dir)) {
  say("Combining ", length(mats), " samples: ", nrow(meta), " cells x ", length(all_genes), " genes (",
      length(shared), " measured in every dataset)")
  pad <- function(m) {
    miss <- setdiff(all_genes, rownames(m))
    if (length(miss)) {
      z <- sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = c(length(miss), ncol(m)),
                        dimnames = list(miss, colnames(m)))
      m <- rbind(m, convert_matrix_type(as(z, "IterableMatrix"), "uint32_t"))
    }
    m[all_genes, ]
  }
  combined <- do.call(cbind, lapply(mats, pad))
  invisible(write_matrix_dir(combined, counts_dir))
}
counts <- open_matrix_dir(counts_dir)
stopifnot(identical(colnames(counts), meta$cell), identical(rownames(counts), all_genes))

# gene table: one row per final feature, with symbol and how each dataset's names mapped to it
gene_tab <- mapping[, .(original_names = paste(sort(unique(original)), collapse = "; "),
                        how = paste(sort(unique(how)), collapse = "; "),
                        datasets = paste(sort(unique(dataset)), collapse = ";")), by = .(gene_id = id)]
gene_tab[, symbol := fifelse(grepl("^ENSG", gene_id), ens2sym$SYMBOL[match(gene_id, ens2sym$ENSEMBL)], gene_id)]
gene_tab[is.na(symbol), symbol := gene_id]
gene_tab[, n_datasets := lengths(strsplit(datasets, ";"))]
gene_tab[, in_all_datasets := gene_id %in% shared]
setcolorder(gene_tab, c("gene_id", "symbol", "n_datasets", "in_all_datasets", "how", "original_names", "datasets"))
fwrite(gene_tab[order(gene_id)], file.path(out, "gene_mapping.csv"))
hm <- mapping[, .N, by = .(dataset, how)]
say("Gene name mapping (features per dataset):\n",
    paste(capture.output(print(dcast(hm, how ~ dataset, value.var = "N", fill = 0), row.names = FALSE)), collapse = "\n"))

# ---- 5. Seurat object ----------------------------------------------------------
say("Building Seurat object")
# Patient / sample info the QC objects don't carry (samples_metadata.csv next to this script):
# fills `patient` where it is missing and adds the per-sample columns below.
pinfo_f <- file.path(root, "samples_metadata.csv")
SAMPLE_COLS <- c(sample_description = "description", enrichment = "enrichment", disease_stage = "disease_stage", grade = "grade",
                 age = "age", sex = "sex", treatment = "treatment")
for (k in names(SAMPLE_COLS)) meta[, (k) := NA_character_]
if (file.exists(pinfo_f)) {
  pinfo <- fread(pinfo_f, colClasses = "character", na.strings = "")
  j <- match(paste(meta$dataset, meta$sample), paste(pinfo$dataset, pinfo$sample))
  fill <- is.na(meta$patient) & !is.na(j)
  meta[fill, patient := pinfo$patient[j[fill]]]
  for (k in names(SAMPLE_COLS)) if (SAMPLE_COLS[[k]] %in% names(pinfo)) meta[, (k) := pinfo[[SAMPLE_COLS[[k]]]][j]]
  meta[, age := as.integer(age)]
}
# patient IDs repeat across datasets (P1, p1, P01 ...), so this one is unique
meta[, patient_uid := fifelse(is.na(patient), NA_character_, paste(dataset, patient, sep = "_"))]
md <- as.data.frame(meta); rownames(md) <- md$cell; md$cell <- NULL
obj <- CreateSeuratObject(counts = counts, meta.data = md, project = "bladder_scRNA")
obj$orig.ident <- factor(obj$sample)   # Seurat guesses this from the cell name; use the real sample ID
Idents(obj) <- "orig.ident"
sym_vec <- setNames(gene_tab$symbol[match(rownames(obj), gene_tab$gene_id)], rownames(obj))  # must be named
obj[["RNA"]][["symbol"]] <- sym_vec
obj <- NormalizeData(obj, verbose = FALSE)   # lazy log-normalisation on the on-disk counts

# ---- 6. variable genes (per dataset, then combined) ---------------------------
say("Selecting variable genes")
libsize <- obj$nCount_RNA
norm <- log1p(multiply_cols(counts, 1e4 / libsize))
mito <- gene_tab[grepl("^MT-", symbol), gene_id]
cand <- setdiff(shared, mito)
ranks <- list()
for (ds in unique(obj$dataset)) {
  cells <- which(obj$dataset == ds)
  st <- matrix_stats(norm[cand, cells], row_stats = "variance")$row_stats
  mu <- st["mean", ]; v <- st["variance", ]
  ok <- mu > 0.0125 & v > 0
  disp <- rep(NA_real_, length(cand)); disp[ok] <- log(v[ok] / mu[ok])
  bins <- cut(mu, breaks = 20)
  z <- ave(disp, bins, FUN = function(d) if (sum(!is.na(d)) > 1) (d - mean(d, na.rm = TRUE)) / sd(d, na.rm = TRUE) else d * NA)
  z[is.na(z)] <- -Inf
  ranks[[ds]] <- data.table(gene = cand, dataset = ds, rank = frank(-z, ties.method = "first"))
}
ranks <- rbindlist(ranks)
hv <- ranks[, .(n_datasets_top = sum(rank <= N_HVG), median_rank = median(rank)), by = gene][
  order(-n_datasets_top, median_rank)]
hvg <- head(hv$gene, N_HVG)
VariableFeatures(obj) <- hvg
fwrite(hv[gene %in% hvg][, symbol := gene_tab$symbol[match(gene, gene_tab$gene_id)]],
       file.path(out, "variable_genes.csv"))

# ---- 7. PCA on scaled variable genes (on disk, never densified) ---------------
say("PCA on ", length(hvg), " variable genes")
hvg_dir <- file.path(out, "tmp_hvg_norm")
if (dir.exists(hvg_dir)) unlink(hvg_dir, recursive = TRUE)
mat <- write_matrix_dir(convert_matrix_type(norm[hvg, ], "float"), hvg_dir)
st  <- matrix_stats(mat, row_stats = "variance")$row_stats
z   <- (mat - st["mean", ]) / sqrt(st["variance", ])
set.seed(42)
sv  <- BPCells::svds(z, k = N_PCS)
emb <- sv$v %*% diag(sv$d); dimnames(emb) <- list(colnames(obj), paste0("PC_", seq_len(N_PCS)))
lod <- sv$u; dimnames(lod) <- list(hvg, paste0("PC_", seq_len(N_PCS)))
obj[["pca"]] <- CreateDimReducObject(embeddings = emb, loadings = lod, key = "PC_", assay = "RNA")

run_umap <- function(x, name, key) {
  say("UMAP: ", name)
  set.seed(42)
  u <- uwot::umap(x, n_neighbors = 30, min_dist = 0.3, metric = "cosine",
                  n_threads = THREADS, n_sgd_threads = THREADS, verbose = FALSE)
  dimnames(u) <- list(rownames(x), paste0(key, 1:2))
  CreateDimReducObject(embeddings = u, key = key, assay = "RNA")
}
obj[["umap_unintegrated"]] <- run_umap(Embeddings(obj, "pca")[, DIMS], "unintegrated", "UMAPunint_")

# ---- 8. Harmony ----------------------------------------------------------------
if (!BATCH %in% names(obj[[]])) stop("MERGE_BATCH column '", BATCH, "' not in the metadata")
if (anyNA(obj[[BATCH]][, 1])) stop(sum(is.na(obj[[BATCH]][, 1])), " cells have no ", BATCH,
                                   " (samples: ", paste(unique(obj$sample[is.na(obj[[BATCH]][, 1])]), collapse = ", "),
                                   "); add them to samples_metadata.csv")
say("Harmony on PCs ", min(DIMS), "-", max(DIMS), ", batch = ", BATCH, " (", length(unique(obj[[BATCH]][, 1])), " groups)")
# Harmony is run on the PCA matrix directly: its Seurat wrapper needs a scale.data
# layer, which is deliberately never built here (it would be a dense ~6 GB matrix).
set.seed(42)
h <- harmony::RunHarmony(Embeddings(obj, "pca")[, DIMS], meta_data = obj[[]], vars_use = BATCH,
                         ncores = THREADS, verbose = FALSE)
colnames(h) <- paste0("harmony_", seq_len(ncol(h)))
obj[["harmony"]] <- CreateDimReducObject(embeddings = h, key = "harmony_", assay = "RNA")
obj[["umap_harmony"]] <- run_umap(Embeddings(obj, "harmony"), "harmony", "UMAPharmony_")

# ---- 9. plots ----------------------------------------------------------------------
say("Plotting")
# Same plots as plot_merged_umaps.R (point size 3), which can also redraw them later on its own.
source(file.path(root, "plot_merged_umaps.R"), local = TRUE)
source(file.path(root, "plot_pca_variance.R"), local = TRUE)

# ---- 10. save ------------------------------------------------------------------------
say("Saving")
fwrite(cbind(cell = colnames(obj), as.data.table(obj[[]]),
             as.data.table(Embeddings(obj, "umap_unintegrated")), as.data.table(Embeddings(obj, "umap_harmony"))),
       file.path(out, "cell_metadata.csv"))
saveRDS(obj, file.path(out, "scRNA_merged_harmony.rds"))
unlink(hvg_dir, recursive = TRUE)
unlink(tmp_dir, recursive = TRUE)
say(sprintf("Done: %s cells x %s genes from %d samples / %d datasets -> %s",
            n_cells, format(nrow(obj), big.mark = ","), nrow(manifest), uniqueN(manifest$dataset), out))
