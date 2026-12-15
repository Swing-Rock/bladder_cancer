# export_visium_for_cell2location.R
# -----------------------------------------------------------------------------
# Step 1 of the Visium cell2location workflow. Python can't read the Seurat .rds
# files that visium_qc.R saves, so this writes each QC'd section in a form
# run_cell2location.py reads, plus the config file that drives it.
#
#   Rscript export_visium_for_cell2location.R <qc_output folder> <results folder> [platform]
#
#   e.g. Rscript 3_spatial_annotation/visium_cell2location/export_visium_for_cell2location.R \
#            D:/bladder/GSE319536/qc_output D:/bladder/GSE319536/spatial_results "Visium FFPE"
#
# The QC output folder is only read. For every <dataset>/<sample>/<sample>.rds in it,
# this writes into the results folder (created if needed; any location)
#   <results>/<dataset>/<sample>/cell2location_input/counts.h5   raw counts of the kept spots
#                                                               (10x .h5 layout, gene symbols)
#   <results>/<dataset>/<sample>/cell2location_input/spots.csv   spot metadata incl. pxl_row / pxl_col
# and one row per section in
#   <results>/cell2location_config.csv
# run_cell2location.py then writes its results next to that config, in <results>/cell2location/.
#
# Rerunning adds new sections to the config and leaves the settings of sections
# already in it as they are (edit them by hand; see the README).
#
# In RStudio: set QC_DIR and OUT_DIR (and PLATFORM) below and click Source.
# -----------------------------------------------------------------------------

QC_DIR   <- "PATH/TO/qc_output"         # <- the visium_qc.R output folder (only read)
OUT_DIR  <- "PATH/TO/spatial_results"   # <- where the results go (created if needed)
PLATFORM <- "Visium"                    # <- a label only: Visium, Visium FFPE, Visium CytAssist, ...

# Defaults written into new config rows (one value per section; edit in the CSV)
DEFAULTS <- list(
  n_cells_per_location = 8,      # expected cells per 55 um spot; check against the H&E
  detection_alpha      = 20,     # cell2location's recommended default
  max_epochs           = 30000
)

suppressPackageStartupMessages({ library(Seurat); library(Matrix); library(hdf5r); library(data.table) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) QC_DIR <- args[1]
if (length(args) >= 2) OUT_DIR <- args[2]
if (length(args) >= 3) PLATFORM <- args[3]
usage <- "Usage: Rscript export_visium_for_cell2location.R <qc_output folder> <results folder> [platform]"
if (length(args) == 2 && grepl("^visium", args[2], ignore.case = TRUE) && !grepl("[/\\\\]", args[2]))
  stop("The 2nd argument is now the results folder, not the platform.\n", usage)
if (!dir.exists(QC_DIR)) stop("QC output folder not found: ", QC_DIR, "\n", usage)
if (startsWith(OUT_DIR, "PATH/TO")) stop("Give the results folder.\n", usage)
QC_DIR <- normalizePath(QC_DIR, winslash = "/")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, winslash = "/")

say <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))

# ---- the sections: <dataset>/<sample>/<sample>.rds --------------------------------
rds <- list.files(QC_DIR, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
rds <- rds[basename(dirname(rds)) == sub("\\.rds$", "", basename(rds))]
rds <- rds[dirname(dirname(dirname(rds))) == QC_DIR]
if (!length(rds)) stop("No <dataset>/<sample>/<sample>.rds files found in ", QC_DIR)
say("%d section(s) in %s", length(rds), QC_DIR)

# ---- 10x-style .h5 (genes x spots, CSC): what run_cell2location.py reads ----------
write_counts_h5 <- function(m, file) {
  m <- as(m, "CsparseMatrix")
  if (any(abs(m@x - round(m@x)) > 1e-6)) stop("counts are not whole numbers: is this the raw counts layer?")
  if (file.exists(file)) file.remove(file)
  h5 <- H5File$new(file, mode = "w")
  on.exit(h5$close_all())
  g <- h5$create_group("matrix")
  g$create_dataset("data",    robj = as.integer(round(m@x)), gzip_level = 4)
  g$create_dataset("indices", robj = as.integer(m@i),        gzip_level = 4)
  g$create_dataset("indptr",  robj = as.integer(m@p))
  g$create_dataset("shape",   robj = as.integer(dim(m)))
  g$create_dataset("barcodes", robj = colnames(m))
  f <- g$create_group("features")
  f$create_dataset("name",         robj = rownames(m))
  f$create_dataset("id",           robj = rownames(m))
  f$create_dataset("feature_type", robj = rep("Gene Expression", nrow(m)))
  f$create_dataset("genome",       robj = rep("", nrow(m)))
  invisible(file)
}

# Spot positions: full-resolution pixels saved by visium_qc.R, or the image's own
spot_positions <- function(obj) {
  md <- obj[[]]
  if (all(c("pxl_row", "pxl_col") %in% names(md))) return(md[, c("pxl_row", "pxl_col")])
  tc <- tryCatch(GetTissueCoordinates(obj), error = function(e) NULL)
  if (is.null(tc)) return(data.frame(pxl_row = NA_real_, pxl_col = NA_real_, row.names = Cells(obj)))
  if (all(c("imagerow", "imagecol") %in% names(tc)))
    return(data.frame(pxl_row = tc$imagerow, pxl_col = tc$imagecol, row.names = rownames(tc))[Cells(obj), ])
  data.frame(pxl_row = tc$x, pxl_col = tc$y, row.names = rownames(tc))[Cells(obj), ]   # Seurat v5: x = row
}

# Path as written to the config: relative to the config's folder (portable between computers)
relative_to <- function(path, base) {
  prefix <- paste0(base, "/")
  if (startsWith(path, prefix)) substring(path, nchar(prefix) + 1) else path
}

rows <- list()
for (f in rds) {
  sample  <- sub("\\.rds$", "", basename(f))
  dataset <- basename(dirname(dirname(f)))
  out     <- file.path(OUT_DIR, dataset, sample, "cell2location_input")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  obj   <- readRDS(f)
  assay <- if ("Spatial" %in% names(obj@assays)) "Spatial" else DefaultAssay(obj)
  a     <- obj[[assay]]
  if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1) a <- SeuratObject::JoinLayers(a)
  counts <- SeuratObject::LayerData(a, layer = "counts")

  md  <- obj[[]][colnames(counts), , drop = FALSE]
  pos <- spot_positions(obj)
  md$pxl_row <- pos[colnames(counts), "pxl_row"]
  md$pxl_col <- pos[colnames(counts), "pxl_col"]
  md$sample_id <- sample
  md$dataset   <- dataset

  write_counts_h5(counts, file.path(out, "counts.h5"))
  fwrite(cbind(spot_id = colnames(counts), md), file.path(out, "spots.csv"))
  say("[%s] %d spots x %d genes -> %s", sample, ncol(counts), nrow(counts), out)

  patient <- if ("patient" %in% names(md)) as.character(md$patient[1]) else ""
  rows[[length(rows) + 1]] <- data.frame(
    sample_id = sample, dataset = dataset, patient = ifelse(is.na(patient), "", patient),
    input = relative_to(normalizePath(out, winslash = "/"), OUT_DIR),
    platform = PLATFORM, n_cells_per_location = DEFAULTS$n_cells_per_location,
    detection_alpha = DEFAULTS$detection_alpha, max_epochs = DEFAULTS$max_epochs,
    notes = "", stringsAsFactors = FALSE)
}
new_rows <- rbindlist(rows)

# ---- config: keep existing rows (and their edited settings), add new sections ------
cfg_file <- file.path(OUT_DIR, "cell2location_config.csv")
if (file.exists(cfg_file)) {
  old <- fread(cfg_file, colClasses = "character")
  add <- new_rows[!sample_id %in% old$sample_id]
  cfg <- rbindlist(list(old, add), fill = TRUE)
  say("Config: %d existing row(s) kept, %d added", nrow(old), nrow(add))
} else {
  cfg <- new_rows
  say("Config: %d row(s) written", nrow(cfg))
}
fwrite(cfg, cfg_file)
say("Done. Check n_cells_per_location and platform in %s, then run run_cell2location.py on it.", cfg_file)
