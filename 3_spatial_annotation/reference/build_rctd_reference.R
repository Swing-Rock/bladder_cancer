# build_rctd_reference.R
# -----------------------------------------------------------------------------
# Second step of building the frozen bladder reference (v1): turns the reference
# cells chosen by build_reference.py into an RCTD (spacexr) reference for Xenium.
# Run once, after build_reference.py, from this folder:
#
#   Rscript build_rctd_reference.R [reference folder]
#
# Default folder: 2_scRNA_merging/_merged_scRNA/spatial_reference_v1/
#
# Reads   rctd_reference_counts.h5   raw counts of the reference cells (gene symbols;
#                                    unmeasured and mitochondrial genes already removed)
#         reference_cells.csv        each cell's cell type
# Writes  bladder_reference_v1_rctd.rds        spacexr Reference object (share this)
#         rctd_reference_summary.csv           cells per type, genes, settings, versions
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({ library(Matrix); library(hdf5r); library(data.table); library(spacexr) })

REFERENCE_VERSION <- "bladder_reference_v1"
LABEL_COLUMN      <- "cell_type"
N_MAX_CELLS       <- 10000   # spacexr's own cap per cell type (build_reference.py already caps)
MIN_UMI           <- 100     # spacexr drops reference cells with fewer total counts

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
args <- commandArgs(trailingOnly = TRUE)
ref_dir <- if (length(args)) args[1] else
  file.path(here, "..", "..", "2_scRNA_merging", "_merged_scRNA", "spatial_reference_v1")
ref_dir <- normalizePath(ref_dir, winslash = "/", mustWork = TRUE)
say <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), sprintf(...)))
t0 <- Sys.time()

read_counts_h5 <- function(file) {
  h5 <- H5File$new(file, mode = "r")
  on.exit(h5$close_all())
  m <- h5[["matrix"]]
  shape <- m[["shape"]][]
  sparseMatrix(i = m[["indices"]][] + 1L, p = m[["indptr"]][], x = as.numeric(m[["data"]][]),
               dims = shape, dimnames = list(m[["features/name"]][], m[["barcodes"]][]))
}

say("Reading reference counts from %s", ref_dir)
counts <- read_counts_h5(file.path(ref_dir, "rctd_reference_counts.h5"))
cells  <- fread(file.path(ref_dir, "reference_cells.csv"))
labels <- setNames(as.character(cells[[LABEL_COLUMN]]), cells$cell)
if (!all(colnames(counts) %in% names(labels))) stop("reference_cells.csv doesn't cover every cell in the counts")
labels <- labels[colnames(counts)]

# spacexr rejects "/" in cell-type names
labels <- gsub("/", "-", labels, fixed = TRUE)
numi   <- colSums(counts)
keep   <- numi >= MIN_UMI
say("%d cells x %d genes; %d cells have < %d counts and are left out", ncol(counts), nrow(counts), sum(!keep), MIN_UMI)
counts <- counts[, keep]; labels <- labels[keep]; numi <- numi[keep]

cell_types <- factor(labels)
names(cell_types) <- colnames(counts)
reference <- Reference(counts = counts, cell_types = cell_types, nUMI = numi, n_max_cells = N_MAX_CELLS)

out <- file.path(ref_dir, paste0(REFERENCE_VERSION, "_rctd.rds"))
saveRDS(reference, out)
per_type <- table(reference@cell_types)
say("Saved %s: %d cells, %d genes, %d cell types", basename(out), ncol(reference@counts), nrow(reference@counts), length(per_type))

fwrite(data.table(
  reference_version = REFERENCE_VERSION, file = basename(out),
  md5 = unname(tools::md5sum(out)),
  cells = ncol(reference@counts), genes = nrow(reference@counts), cell_types = length(per_type),
  cells_per_type = paste(sprintf("%s=%d", names(per_type), as.integer(per_type)), collapse = "; "),
  label_column = LABEL_COLUMN, n_max_cells = N_MAX_CELLS, min_umi = MIN_UMI,
  created = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
  runtime_minutes = round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
  r_version = paste(R.version$major, R.version$minor, sep = "."),
  spacexr_version = as.character(packageVersion("spacexr"))),
  file.path(ref_dir, "rctd_reference_summary.csv"))
say("Done")
