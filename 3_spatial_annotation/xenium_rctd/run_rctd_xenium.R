# run_rctd_xenium.R
# -----------------------------------------------------------------------------
# Cell-type labels for Xenium cells with RCTD (spacexr) in doublet mode, using
# the frozen bladder scRNA-seq reference (v1).
#
#   Rscript run_rctd_xenium.R <xenium_qc output folder> <bladder_reference_v1_rctd.rds> <results folder>
#
#   e.g. Rscript 3_spatial_annotation/xenium_rctd/run_rctd_xenium.R \
#            D:/bladder/DUTRENEO/qc_output /shared/spatial_reference_v1/bladder_reference_v1_rctd.rds \
#            D:/bladder/DUTRENEO/spatial_results
#
# In RStudio: set QC_DIR, REFERENCE_RDS and OUT_DIR below and click Source.
#
# Why doublet mode: a Xenium cell outline often picks up transcripts from its
# neighbour. Doublet mode lets RCTD call a cell one type ("singlet") or a mix of
# two ("doublet"), instead of forcing a single label onto a mixed cell.
#
# The QC output folder is only read. For every <dataset>/<sample>/<sample>.rds in it
# (from xenium_qc.R) this writes into the results folder (created if needed; any location)
#   <results>/<dataset>/<sample>/rctd/<sample>_rctd.csv     one row per cell: label, class, weights
#   <results>/<dataset>/<sample>/rctd/<sample>_rctd_results.rds  spacexr results (for re-use)
#   <results>/<dataset>/<sample>/rctd/<sample>_with_rctd.rds  copy of the QC'd object with rctd_*
#                                                  columns added (ADD_TO_RDS)
#   <results>/<dataset>/<sample>/rctd/01_cell_type_maps.png  where each cell type sits
#   <results>/<dataset>/<sample>/rctd/02_cell_types.png      cells per type and per RCTD class
#   <results>/rctd_summary.csv                     one row per sample: EVERY setting
#                                                  used, genes, cells per class/type,
#                                                  runtime, versions
#   <results>/rctd_log.txt
#
# Labels (rctd_cell_type)
#   singlet, doublet_certain, doublet_uncertain -> first_type (the main type)
#   reject                                      -> "Unassigned" (no confident fit)
#   too few counts to score (UMI_min, counts_MIN) -> "Not scored"
# -----------------------------------------------------------------------------

QC_DIR        <- "PATH/TO/qc_output"                                         # <- xenium_qc.R output folder (only read)
REFERENCE_RDS <- "PATH/TO/spatial_reference_v1/bladder_reference_v1_rctd.rds"  # <- shared frozen reference
OUT_DIR       <- "PATH/TO/spatial_results"                                   # <- where the results go (created if needed)

PARAMS <- list(
  doublet_mode      = "doublet",
  # Xenium cells are sparse (median 6-80 transcripts in this project's data), so the
  # count thresholds are far below RCTD's Visium-oriented defaults (100 / 10 / 300).
  UMI_min           = 10,     # cells with fewer transcripts aren't scored (= the QC floor)
  counts_MIN        = 5,      # ... nor cells with fewer counts in RCTD's selected genes
  UMI_min_sigma     = 100,    # cells used to fit RCTD's noise model need this many
                              # (lowered to the sample's 90th percentile if few cells reach it)
  gene_cutoff       = 0.000125, gene_cutoff_reg = 0.0002,   # RCTD defaults: which genes
  fc_cutoff         = 0.5,      fc_cutoff_reg   = 0.75,     # are informative
  CELL_MIN_INSTANCE = 25,     # reference cell types need this many cells
  min_shared_genes  = 50      # stop if the panel shares fewer genes with the reference
)
N_CORES    <- max(1, parallel::detectCores() - 2)
ADD_TO_RDS <- TRUE     # also save a copy of each <sample>.rds with rctd_* columns (as large as the QC .rds)
OVERWRITE  <- FALSE    # TRUE = rerun samples that already have rctd/<sample>_rctd.csv
REFERENCE_VERSION <- "bladder_reference_v1"

suppressPackageStartupMessages({
  library(Seurat); library(Matrix); library(data.table); library(ggplot2); library(spacexr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) QC_DIR <- args[1]
if (length(args) >= 2) REFERENCE_RDS <- args[2]
if (length(args) >= 3) OUT_DIR <- args[3]
usage <- "Usage: Rscript run_rctd_xenium.R <qc_output folder> <bladder_reference_v1_rctd.rds> <results folder>"
if (!dir.exists(QC_DIR)) stop("QC output folder not found: ", QC_DIR, "\n", usage)
if (!file.exists(REFERENCE_RDS)) stop("Reference not found: ", REFERENCE_RDS, "\n", usage)
if (startsWith(OUT_DIR, "PATH/TO")) stop("Give the results folder (3rd argument).\n", usage)
QC_DIR <- normalizePath(QC_DIR, winslash = "/")
REFERENCE_RDS <- normalizePath(REFERENCE_RDS, winslash = "/")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_DIR <- normalizePath(OUT_DIR, winslash = "/")

log_file <- file.path(OUT_DIR, "rctd_log.txt")
say <- function(...) {
  line <- sprintf("[%s] %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...))
  message(line)
  cat(line, "\n", file = log_file, append = TRUE, sep = "")
}

COLOR_HIGHLIGHT <- "#257de0"; COLOR_OTHER <- "#d9d9d9"; COLOR_TEXT <- "#191919"; COLOR_TEXT_2 <- "#666666"

# ---- reference + gene names ----------------------------------------------------------
say("Reference: %s", REFERENCE_RDS)
reference <- readRDS(REFERENCE_RDS)
ref_genes <- rownames(reference@counts)
ref_md5   <- unname(tools::md5sum(REFERENCE_RDS))

# Other names of reference genes (older symbols, Ensembl IDs) -> reference symbol
alias <- character()
genes_file <- file.path(dirname(REFERENCE_RDS), "reference_genes.csv")
if (file.exists(genes_file)) {
  gt <- fread(genes_file)
  gt <- gt[symbol %in% ref_genes]
  for (k in seq_len(nrow(gt))) {
    others <- trimws(c(gt$gene_id[k], strsplit(gt$other_names[k], ";", fixed = TRUE)[[1]]))
    others <- others[nzchar(others) & !is.na(others) & !others %in% ref_genes & !others %in% names(alias)]
    alias[others] <- gt$symbol[k]
  }
} else say("WARNING: %s not found; genes are matched by symbol only", genes_file)

match_genes <- function(counts) {
  rn <- rownames(counts)
  target <- ifelse(rn %in% ref_genes, rn, unname(alias[rn]))
  renamed <- !is.na(target) & target != rn & !target %in% rn
  rownames(counts)[renamed] <- target[renamed]
  list(counts = counts, n_renamed = sum(renamed),
       n_shared = sum(rownames(counts) %in% ref_genes))
}

# ---- samples ---------------------------------------------------------------------------
rds <- list.files(QC_DIR, pattern = "\\.rds$", recursive = TRUE, full.names = TRUE)
rds <- rds[basename(dirname(rds)) == sub("\\.rds$", "", basename(rds))]
rds <- rds[dirname(dirname(dirname(rds))) == QC_DIR]
if (!length(rds)) stop("No <dataset>/<sample>/<sample>.rds files found in ", QC_DIR)
say("%d sample(s) in %s; results to %s; %d cores", length(rds), QC_DIR, OUT_DIR, N_CORES)

cell_xy <- function(obj) {
  md <- obj[[]]
  if (all(c("x", "y") %in% names(md)) && any(is.finite(md$x))) return(data.frame(x = md$x, y = md$y, row.names = Cells(obj)))
  tc <- GetTissueCoordinates(obj)
  data.frame(x = tc$x, y = tc$y, row.names = tc$cell)[Cells(obj), ]
}

plot_maps <- function(tab, file, sample_id) {
  types <- setdiff(names(sort(table(tab$rctd_cell_type), decreasing = TRUE)), c("Unassigned", "Not scored"))
  types <- c(types, intersect(c("Unassigned", "Not scored"), unique(tab$rctd_cell_type)))
  bg <- tab[, .(x, y)]
  fg <- tab[, .(x, y, panel = factor(rctd_cell_type, levels = types))]
  n  <- fg[, .N, by = panel]
  labs <- setNames(sprintf("%s (%s)", n$panel, format(n$N, big.mark = ",", trim = TRUE)), n$panel)
  ncol <- min(4, length(types)); nrow <- ceiling(length(types) / ncol)
  pt <- if (nrow(tab) > 50000) 0.05 else 0.3
  p <- ggplot() +
    geom_point(data = bg, aes(x, y), colour = COLOR_OTHER, size = pt, shape = 16) +
    geom_point(data = fg, aes(x, y), colour = COLOR_HIGHLIGHT, size = pt, shape = 16) +
    facet_wrap(~panel, ncol = ncol, labeller = as_labeller(labs)) +
    scale_y_reverse() + coord_equal() +
    labs(title = sprintf("%s: where each RCTD cell type sits (blue; grey = all other cells)", sample_id), x = NULL, y = NULL) +
    theme_void(base_size = 10) +
    theme(strip.text = element_text(colour = COLOR_TEXT, margin = margin(4, 0, 4, 0)),
          plot.title = element_text(colour = COLOR_TEXT, face = "bold", margin = margin(0, 0, 8, 0)),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.background = element_rect(fill = "white", colour = NA))
  ggsave(file, p, width = 3.2 * ncol + 0.5, height = 3.2 * nrow + 0.7, dpi = 150, limitsize = FALSE)
}

plot_counts <- function(tab, file, sample_id) {
  d <- rbind(
    tab[, .(n = .N), by = .(level = rctd_cell_type)][, chart := "Cells per type (rctd_cell_type)"],
    tab[, .(n = .N), by = .(level = rctd_class)][, chart := "Cells per RCTD class"])
  d[, pct := 100 * n / nrow(tab)]
  d[, level := factor(level, levels = rev(unique(level[order(chart, -n)])))]
  p <- ggplot(d, aes(n, level)) +
    geom_col(fill = COLOR_HIGHLIGHT, width = 0.7) +
    geom_text(aes(label = sprintf("%s (%.1f%%)", format(n, big.mark = ","), pct)), hjust = -0.1, size = 3, colour = COLOR_TEXT) +
    facet_wrap(~chart, scales = "free", ncol = 2) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.35)), labels = scales::label_comma()) +
    labs(title = sprintf("%s: %s cells", sample_id, format(nrow(tab), big.mark = ",")), x = "Cells", y = NULL) +
    theme_minimal(base_size = 10) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "#e6e6e6"),
          axis.text = element_text(colour = COLOR_TEXT_2), strip.text = element_text(colour = COLOR_TEXT, face = "bold", hjust = 0),
          plot.title = element_text(colour = COLOR_TEXT, face = "bold"),
          plot.background = element_rect(fill = "white", colour = NA))
  ggsave(file, p, width = 10, height = 0.28 * max(table(d$chart)) + 1.6, dpi = 150)
}

# ---- one sample -------------------------------------------------------------------------
run_sample <- function(f) {
  sample  <- sub("\\.rds$", "", basename(f))
  dataset <- basename(dirname(dirname(f)))
  out     <- file.path(OUT_DIR, dataset, sample, "rctd")
  res_csv <- file.path(out, paste0(sample, "_rctd.csv"))
  if (file.exists(res_csv) && !OVERWRITE) { say("[%s] already done (OVERWRITE = FALSE); skipped", sample); return(NULL) }
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()

  obj   <- readRDS(f)
  assay <- if ("Xenium" %in% names(obj@assays)) "Xenium" else DefaultAssay(obj)
  a     <- obj[[assay]]
  if (inherits(a, "Assay5") && length(SeuratObject::Layers(a, search = "counts")) > 1) a <- SeuratObject::JoinLayers(a)
  counts <- SeuratObject::LayerData(a, layer = "counts")
  genes_panel <- nrow(counts)

  g <- match_genes(counts); counts <- g$counts
  say("[%s] %d cells; %d of %d panel genes in the reference (%d matched by another name)",
      sample, ncol(counts), g$n_shared, genes_panel, g$n_renamed)
  if (g$n_shared < PARAMS$min_shared_genes)
    stop(sprintf("only %d genes shared with the reference (min_shared_genes = %d). Are both gene symbols?",
                 g$n_shared, PARAMS$min_shared_genes))

  xy   <- cell_xy(obj)[colnames(counts), ]
  numi <- colSums(counts)
  sigma_min <- min(PARAMS$UMI_min_sigma, max(PARAMS$UMI_min, floor(quantile(numi, 0.9))))
  if (sigma_min < PARAMS$UMI_min_sigma)
    say("[%s] UMI_min_sigma lowered to %d (90th percentile of transcripts per cell)", sample, sigma_min)

  puck <- SpatialRNA(coords = xy, counts = counts, nUMI = numi)
  rctd <- create.RCTD(puck, reference, max_cores = N_CORES,
                      gene_cutoff = PARAMS$gene_cutoff, fc_cutoff = PARAMS$fc_cutoff,
                      gene_cutoff_reg = PARAMS$gene_cutoff_reg, fc_cutoff_reg = PARAMS$fc_cutoff_reg,
                      UMI_min = PARAMS$UMI_min, counts_MIN = PARAMS$counts_MIN,
                      UMI_min_sigma = sigma_min, CELL_MIN_INSTANCE = PARAMS$CELL_MIN_INSTANCE)
  genes_used <- length(rctd@internal_vars$gene_list_reg)
  rctd <- run.RCTD(rctd, doublet_mode = PARAMS$doublet_mode)

  rdf <- rctd@results$results_df
  wd  <- rctd@results$weights_doublet
  w   <- as.matrix(normalize_weights(rctd@results$weights))
  scored <- rownames(rdf)

  tab <- data.table(cell = colnames(counts), x = xy$x, y = xy$y, nCount = as.numeric(numi),
                    rctd_class = "not_scored", rctd_first_type = NA_character_, rctd_second_type = NA_character_,
                    rctd_weight_first = NA_real_, rctd_weight_second = NA_real_)
  i <- match(scored, tab$cell)
  tab[i, `:=`(rctd_class = as.character(rdf$spot_class),
              rctd_first_type = as.character(rdf$first_type), rctd_second_type = as.character(rdf$second_type),
              rctd_weight_first = wd[scored, 1], rctd_weight_second = wd[scored, 2])]
  tab[, rctd_cell_type := fifelse(rctd_class == "not_scored", "Not scored",
                          fifelse(rctd_class == "reject", "Unassigned", rctd_first_type))]
  # Full-mode weights (each cell's mix over all types, sums to 1)
  wt <- as.data.table(w[scored, , drop = FALSE]); setnames(wt, paste0("rctd_w_", make.names(colnames(w))))
  tab <- cbind(tab, wt[match(tab$cell, scored)])
  fwrite(tab, res_csv)
  saveRDS(rctd@results, file.path(out, paste0(sample, "_rctd_results.rds")))

  plot_maps(tab, file.path(out, "01_cell_type_maps.png"), sample)
  plot_counts(tab, file.path(out, "02_cell_types.png"), sample)

  if (ADD_TO_RDS) {
    md <- as.data.frame(tab[, .(rctd_cell_type, rctd_class, rctd_first_type, rctd_second_type,
                                rctd_weight_first, rctd_weight_second)])
    rownames(md) <- tab$cell
    obj <- AddMetaData(obj, md[Cells(obj), ])
    saveRDS(obj, file.path(out, paste0(sample, "_with_rctd.rds")))
  }

  minutes <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
  classes <- table(factor(tab$rctd_class, levels = c("singlet", "doublet_certain", "doublet_uncertain", "reject", "not_scored")))
  types   <- table(tab$rctd_cell_type)
  say("[%s] done in %.1f min: %s", sample, minutes,
      paste(sprintf("%s %d", names(classes), as.integer(classes)), collapse = ", "))

  row <- c(list(
    dataset = dataset, sample_id = sample, status = "done", input = f,
    reference_version = REFERENCE_VERSION, reference_file = REFERENCE_RDS, reference_md5 = ref_md5,
    reference_genes = length(ref_genes), reference_cell_types = length(levels(reference@cell_types)),
    panel_genes = genes_panel, genes_shared = g$n_shared, genes_matched_by_other_name = g$n_renamed,
    genes_used_by_rctd = genes_used,
    cells_in = ncol(counts), median_transcripts_per_cell = median(numi),
    UMI_min_sigma_used = sigma_min),
    PARAMS, list(n_cores = N_CORES),
    setNames(as.list(as.integer(classes)), paste0("cells_", names(classes))),
    setNames(as.list(as.integer(types)), paste0("n_", make.names(names(types)))),
    list(runtime_minutes = minutes, finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S"),
         r_version = paste(R.version$major, R.version$minor, sep = "."),
         spacexr_version = as.character(packageVersion("spacexr")),
         seurat_version = as.character(packageVersion("Seurat"))))
  as.data.table(row)
}

# ---- all samples --------------------------------------------------------------------------
rows <- list(); failures <- list()
for (f in rds) {
  r <- tryCatch(run_sample(f), error = function(e) {
    say("[%s] ERROR: %s", basename(f), conditionMessage(e)); failures[[basename(f)]] <<- conditionMessage(e); NULL })
  if (!is.null(r)) rows[[length(rows) + 1]] <- r
}

summary_file <- file.path(OUT_DIR, "rctd_summary.csv")
if (length(rows)) {
  new <- rbindlist(rows, fill = TRUE)
  if (file.exists(summary_file)) {               # keep earlier samples' rows
    old <- fread(summary_file, colClasses = "character")
    old <- old[!sample_id %in% new$sample_id]
    new <- rbindlist(list(old, new[, lapply(.SD, as.character)]), fill = TRUE)
  }
  fwrite(new, summary_file)
  say("Summary: %s", summary_file)
}
if (length(failures)) stop(sprintf("%d sample(s) failed: %s. See %s", length(failures),
                                   paste(names(failures), collapse = ", "), log_file))
say("All samples done")
