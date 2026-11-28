# export_h5ad.R
# -----------------------------------------------------------------------------
# Writes the merged object made by merge_scrna.R as ONE .h5ad (AnnData) file for
# sharing: opens in Python (scanpy) and R without needing the counts_bpcells/ folder.
#
#   Rscript export_h5ad.R                  # _merged_scRNA/ -> _merged_scRNA/scRNA_merged_harmony.h5ad
#   Rscript export_h5ad.R <merged_dir>
#
# Needs Python with anndata + h5py (Anaconda has both). Set H5AD_PYTHON to pick a
# specific python.exe; otherwise Anaconda's and then the PATH python are tried.
#
# File contents
#   X     raw UMI counts (cells x genes, float32, sparse CSR, gzip). Not normalised:
#         run sc.pp.normalize_total + sc.pp.log1p (or Seurat NormalizeData) after loading.
#   obs   all cell metadata (dataset, sample, patient, patient_uid, sample_description,
#         enrichment, disease_stage, grade, age, sex, treatment, QC metrics, cell-type labels,
#         prior_* labels from the earlier annotation)
#   var   index = Ensembl gene ID (or the original name when there is none);
#         gene_symbol, highly_variable (the 2,000 genes used for PCA),
#         in_all_datasets, n_datasets, datasets (which datasets measured the gene)
#   obsm  X_pca (50), X_harmony (30), X_umap (from Harmony), X_umap_unintegrated
#   uns   pca: variance, variance_ratio; merge_info: how the object was made
#
# The counts are streamed from disk by BPCells, so memory use stays low.
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({ library(Seurat); library(BPCells); library(data.table); library(jsonlite) })

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
args <- commandArgs(trailingOnly = TRUE)
out  <- normalizePath(if (length(args)) args[1] else file.path(here, "_merged_scRNA"), winslash = "/")
rds  <- file.path(out, "scRNA_merged_harmony.rds")
h5ad <- file.path(out, "scRNA_merged_harmony.h5ad")
tmp  <- file.path(out, "tmp_h5ad"); dir.create(tmp, showWarnings = FALSE)
say <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...)))

# ---- python with anndata --------------------------------------------------------
cands <- unique(c(Sys.getenv("H5AD_PYTHON"),
                  file.path(Sys.getenv("USERPROFILE"), "anaconda3", "python.exe"),
                  file.path(Sys.getenv("USERPROFILE"), "miniconda3", "python.exe"),
                  Sys.which("python3"), Sys.which("python")))
cands <- cands[nzchar(cands) & file.exists(cands)]
py <- NULL
for (p in cands) if (identical(suppressWarnings(system2(p, c("-c", shQuote("import anndata, h5py")),
                                                        stdout = FALSE, stderr = FALSE)), 0L)) { py <- p; break }
if (is.null(py)) stop("No python with anndata + h5py found; set H5AD_PYTHON to one")
say("Python: ", py)

# ---- object ------------------------------------------------------------------------
say("Loading ", rds)
obj <- readRDS(rds)
cells <- colnames(obj); genes <- rownames(obj)

# ---- obs / var / obsm / uns to temporary files ------------------------------------
say("Writing metadata")
obs <- as.data.table(obj[[]], keep.rownames = "cell")
obs[, orig.ident := as.character(orig.ident)]
fwrite(obs, file.path(tmp, "obs.csv"))

gm <- fread(file.path(out, "gene_mapping.csv"))
gi <- match(genes, gm$gene_id)
fm <- obj[["RNA"]][[]]
var <- data.table(gene_id = genes,
                  gene_symbol = if ("symbol" %in% names(fm)) fm[genes, "symbol"] else gm$symbol[gi],
                  highly_variable = genes %in% VariableFeatures(obj),
                  in_all_datasets = gm$in_all_datasets[gi],
                  n_datasets = gm$n_datasets[gi],
                  datasets = gm$datasets[gi])
fwrite(var, file.path(tmp, "var.csv"))

obsm_names <- c(pca = "X_pca", harmony = "X_harmony", umap_harmony = "X_umap", umap_unintegrated = "X_umap_unintegrated")
for (r in names(obsm_names)) {
  if (!r %in% Reductions(obj)) next
  e <- Embeddings(obj, r)
  stopifnot(identical(rownames(e), cells))
  fwrite(as.data.table(e), file.path(tmp, paste0("obsm_", obsm_names[[r]], ".csv")))
}

# how the object was made: read from the last run in merge_log.txt
log_lines <- if (file.exists(file.path(out, "merge_log.txt"))) readLines(file.path(out, "merge_log.txt")) else character()
last_run <- if (length(log_lines)) log_lines[max(c(1, grep("^====", log_lines))):length(log_lines)] else character()
grab <- function(pat) { m <- regmatches(last_run, regexpr(pat, last_run, perl = TRUE)); if (length(m)) m[length(m)] else NA }
emb <- Embeddings(obj, "pca"); n_hvg <- nrow(Loadings(obj[["pca"]]))
pc_var <- apply(emb, 2, var)
uns <- list(
  pca = list(variance = unname(pc_var), variance_ratio = unname(pc_var / n_hvg)),
  merge_info = list(
    created = format(Sys.time(), "%Y-%m-%d %H:%M"),
    source_object = rds,
    X = "raw UMI counts (not normalised)",
    gene_ids = "Ensembl gene IDs (org.Hs.eg.db); names without an Ensembl match kept as is; see var.gene_symbol",
    harmony_batch = sub(".*batch = ([^ ]+).*", "\\1", grab("Harmony on PCs.*")),
    harmony_dims = sub(".*Harmony on PCs ([0-9]+-[0-9]+).*", "\\1", grab("Harmony on PCs [0-9]+-[0-9]+")),
    excluded_datasets = paste(sub(".*Excluding dataset ([^ ]+).*", "\\1",
                                  grep("Excluding dataset", last_run, value = TRUE)), collapse = ","),
    excluded_samples = paste(sub(".*\\(MERGE_EXCLUDE_SAMPLES\\): *", "",
                                 grep("MERGE_EXCLUDE_SAMPLES", last_run, value = TRUE)), collapse = ", "),
    n_variable_genes = n_hvg,
    n_pcs = ncol(emb),
    umap = "uwot, n_neighbors = 30, min_dist = 0.3, metric = cosine",
    note = "prior_cell_label / prior_cell_lineage / prior_cnv_status come from the earlier per-sample annotation and will be redone"))
write_json(uns, file.path(tmp, "uns.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)

# ---- X: stream the counts into the .h5ad -----------------------------------------
if (file.exists(h5ad)) file.remove(h5ad)
say("Writing counts to ", h5ad, " (", format(ncol(obj), big.mark = ","), " cells x ",
    format(nrow(obj), big.mark = ","), " genes; this is the slow part)")
cnt <- convert_matrix_type(LayerData(obj, layer = "counts"), "float")
invisible(write_matrix_anndata_hdf5(cnt, h5ad, group = "X", chunk_size = 65536L, gzip_level = 4L))

# ---- python: add obs / var / obsm / uns and check the file -----------------------
say("Adding metadata with anndata")
res <- system2(py, c(shQuote(file.path(here, "export_h5ad_finish.py")), shQuote(h5ad), shQuote(tmp)),
               stdout = "", stderr = "")
if (!identical(res, 0L)) stop("export_h5ad_finish.py failed (exit ", res, "); temporary files left in ", tmp)
unlink(tmp, recursive = TRUE)
say(sprintf("Done: %s (%.2f GB)", h5ad, file.size(h5ad) / 1024^3))
