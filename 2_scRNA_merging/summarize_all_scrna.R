# summarize_all_scrna.R
# -----------------------------------------------------------------------------
# Adds up the QC + annotation results of every scRNA-seq dataset in this folder.
#
# Run from anywhere:
#   Rscript summarize_all_scrna.R                # uses the folder this script is in
#   Rscript summarize_all_scrna.R <results_dir>  # or point it at another folder
#
# It understands both output layouts the QC explorer has produced:
#   * new layout : <dataset>/qc_output/summary.csv  + qc_output/<DS>/<sample>/<sample>_cells.csv
#   * old layout : <dataset>/qc output*/all_samples_summary.csv
#                  + <dataset>/annotations/<sample>/<sample>_cells.csv
# Datasets listed in USE_ANNOTATION (default GSE222315) count their annotated cells as
# kept, so the totals match merge_scrna.R; cells the annotation run's QC removed show
# as "reason not recorded".
# Xenium datasets (no summary.csv) are counted from their per-cell tables and
# labelled "Xenium". Bulk RNA-seq datasets have no cells, so they appear in
# per_dataset_totals.csv as sample counts only (data_type = "bulk RNA-seq").
#
# Writes to <results_dir>/_all_datasets_summary/:
#   per_sample_qc.csv            one row per sample: cells in/kept, why cells were removed
#   per_dataset_totals.csv       the same summed per dataset, plus a TOTAL row
#   cell_types_long.csv          dataset x sample x cell_label counts (kept cells only)
#   cell_types_by_dataset.csv    cell_label x dataset count matrix (+ total + % of all)
#   lineages_by_dataset.csv      same, using the coarser cell_lineage
#   malignant_by_sample.csv      CNV calls (malignant / normal / reference) per sample
#   plot_cells_kept.png          cells kept + cells removed (split by reason) per dataset
#   plot_lineage_composition.png lineage make-up of each dataset
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 1) {
  root <- args[1]
} else {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  root <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
}
root <- normalizePath(root, winslash = "/")
out_dir <- file.path(root, "_all_datasets_summary")
dir.create(out_dir, showWarnings = FALSE)

removal_cols <- c("low_counts", "high_counts", "low_features", "high_features",
                  "high_mito", "doublets", "high_contamination", "high_control", "reason_not_recorded")
# Old-layout datasets whose kept cells are the annotated cells (annotations/<sample>/<sample>_cells.csv),
# not the local QC run's (same setting as merge_scrna.R). Their removal reasons come from a QC run
# that isn't stored here, so removed cells are counted as reason_not_recorded.
USE_ANN <- trimws(strsplit(Sys.getenv("USE_ANNOTATION", "GSE222315"), ",")[[1]])
count_cols <- c("barcodes_in", "cells_in", removal_cols, "cells_kept")

# ---- 1. find datasets -------------------------------------------------------
data_root <- if (dir.exists(file.path(root, "_datasets"))) file.path(root, "_datasets") else root
datasets <- list.dirs(data_root, recursive = FALSE, full.names = TRUE)
datasets <- datasets[!grepl("^[_.]", basename(datasets))]

all_files <- function(dir, pattern) {
  f <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  f[!grepl("working_files", f)]
}

qc_rows <- list(); cell_files <- list(); bulk_rows <- list(); skipped <- character()

# Per-sample QC counts rebuilt from the per-cell tables (used when a dataset has
# no summary.csv, e.g. Xenium): one column per qc_reason.
qc_from_cells <- function(files, ds) {
  rbindlist(lapply(files, function(f) {
    d <- fread(f, select = c("qc_reason", "keep"), showProgress = FALSE)
    d[qc_reason == "doublet", qc_reason := "doublets"]
    r <- as.list(table(d$qc_reason[d$qc_reason != "pass"]))
    data.table(dataset = ds, sample_id = sub("_cells\\.csv$", "", basename(f)),
               barcodes_in = nrow(d), cells_in = nrow(d),
               cells_kept = sum(d$keep %in% c(TRUE, "TRUE")), as.data.table(r))
  }), fill = TRUE)
}

for (ds_dir in datasets) {
  ds <- basename(ds_dir)

  # Pick the per-sample QC table: new-layout summary.csv with cells_kept, else
  # old-layout all_samples_summary.csv. annotations/summary.csv has no counts.
  cand <- c(all_files(ds_dir, "^summary\\.csv$"), all_files(ds_dir, "^all_samples_summary\\.csv$"))
  qc <- NULL; bulk <- NULL
  for (f in cand) {
    d <- fread(f, showProgress = FALSE)
    if ("cells_kept" %in% names(d) && any(c("sample_id", "sample") %in% names(d))) { qc <- d; break }
    if ("data_type" %in% names(d) && grepl("bulk", d$data_type[1], ignore.case = TRUE)) bulk <- d
  }

  # Bulk RNA-seq: no cells, so it is reported as samples only.
  if (is.null(qc) && !is.null(bulk)) {
    sq <- all_files(ds_dir, "sample_qc\\.csv$")
    # samples with any QC flag (a sample can carry several); duplicate-patient is not a QC failure
    n_flag <- function(s, cols) if (!length(cols)) 0L else
      sum(Reduce(`|`, lapply(s[, ..cols], function(x) x %in% c(TRUE, "True", "TRUE"))))
    flag_txt <- if (length(sq)) {
      s <- fread(sq[1]); fc <- grep("^flag_", names(s), value = TRUE)
      dup <- grep("duplicate", fc, value = TRUE)
      sprintf("%d QC-flagged, %d from a repeated patient", n_flag(s, setdiff(fc, dup)), n_flag(s, dup))
    } else "flags unknown"
    bulk_rows[[ds]] <- data.table(dataset = ds, data_type = "bulk RNA-seq", samples = bulk$samples[1],
                                  note = sprintf("%s patients; %s; %s removed", bulk$patients[1], flag_txt,
                                                 if ("samples_removed" %in% names(bulk)) bulk$samples_removed[1] else "?"))
    next
  }

  cells <- all_files(ds_dir, "_cells\\.csv$")
  dtype <- "scRNA-seq"
  if (length(cells) && any(grepl("Xenium", names(fread(cells[1], nrows = 0))))) dtype <- "Xenium"
  if (is.null(qc) && length(cells)) qc <- qc_from_cells(cells, ds)
  if (is.null(qc)) { skipped <- c(skipped, paste0(ds, " (no QC summary or per-cell tables found)")); next }

  if (!"sample_id" %in% names(qc)) setnames(qc, "sample", "sample_id")
  if (ds %in% USE_ANN && length(cells)) {   # kept = annotated cells; same raw input, removal reasons not stored here
    n_ann <- vapply(cells, function(f) nrow(fread(f, select = 1L, showProgress = FALSE)), 0L)
    names(n_ann) <- sub("_cells\\.csv$", "", basename(cells))
    qc <- qc[sample_id %in% names(n_ann)]
    qc[, cells_kept := n_ann[sample_id]]
    for (cc in intersect(removal_cols, names(qc))) set(qc, j = cc, value = 0)
    qc[, reason_not_recorded := cells_in - cells_kept]
    qc[, pct_kept := round(100 * cells_kept / cells_in, 1)]
  }
  qc[, dataset := ds]  # use the folder name so datasets line up (e.g. dryad vs Dryad)
  qc[, data_type := dtype]
  for (cc in count_cols) if (!cc %in% names(qc)) qc[, (cc) := if (cc %in% removal_cols) 0 else NA_real_]
  keep_cols <- c("dataset", "data_type", "sample_id", intersect(c("patient", "status"), names(qc)), count_cols,
                 intersect(c("median_decontX_pct", "median_counts", "median_features", "median_mito"), names(qc)))
  qc_rows[[ds]] <- qc[, ..keep_cols]
  cell_files[[ds]] <- cells
}

qc_all <- rbindlist(qc_rows, fill = TRUE)
for (cc in count_cols) set(qc_all, j = cc, value = as.numeric(qc_all[[cc]]))
for (cc in removal_cols) set(qc_all, i = which(is.na(qc_all[[cc]])), j = cc, value = 0)
qc_all[, pct_kept := round(100 * cells_kept / cells_in, 1)]
bulk_all <- rbindlist(bulk_rows, fill = TRUE)

# ---- 2. per-cell tables: exact cell-type + malignant counts ----------------
read_kept_cells <- function(f, ds) {
  hdr <- names(fread(f, nrows = 0))
  want <- intersect(c("sample", "keep", "cell_label", "cell_lineage", "cnv_status"), hdr)
  d <- fread(f, select = want, showProgress = FALSE)
  if ("keep" %in% names(d)) d <- d[keep %in% c(TRUE, "TRUE")]   # annotation-only tables hold kept cells only
  smp <- sub("_cells\\.csv$", "", basename(f))
  data.table(dataset = ds, sample_id = smp,
             cell_label   = if ("cell_label"   %in% names(d)) d$cell_label   else NA_character_,
             cell_lineage = if ("cell_lineage" %in% names(d)) d$cell_lineage else NA_character_,
             cnv_status   = if ("cnv_status"   %in% names(d)) d$cnv_status   else NA_character_)
}

message("Reading per-cell tables ...")
cells_all <- rbindlist(unlist(lapply(names(cell_files), function(ds)
  lapply(cell_files[[ds]], read_kept_cells, ds = ds)), recursive = FALSE))
cells_all[is.na(cell_label) | cell_label == "", cell_label := "(unlabelled)"]
cells_all[is.na(cell_lineage) | cell_lineage == "", cell_lineage := "(unlabelled)"]
cells_all[is.na(cnv_status) | cnv_status == "", cnv_status := "not run"]

# Sanity check: annotated cells per sample should equal cells_kept from the QC table
chk <- merge(qc_all[, .(dataset, sample_id, cells_kept)],
             cells_all[, .(annotated = .N), by = .(dataset, sample_id)], all = TRUE)
mismatch <- chk[is.na(annotated) | is.na(cells_kept) | annotated != cells_kept]

# ---- 3. tables --------------------------------------------------------------
per_dataset <- qc_all[, c(list(samples = .N), lapply(.SD, sum, na.rm = TRUE)),
                      by = .(dataset, data_type), .SDcols = count_cols]
mal <- dcast(cells_all[, .N, by = .(dataset, cnv_status)], dataset ~ cnv_status, value.var = "N", fill = 0)
per_dataset <- merge(per_dataset, mal, by = "dataset", all.x = TRUE)
per_dataset <- rbind(per_dataset, bulk_all, fill = TRUE)   # bulk: samples only, no cell counts
total <- per_dataset[, c(list(dataset = "TOTAL", data_type = "all"), lapply(.SD, sum, na.rm = TRUE)),
                     .SDcols = setdiff(names(per_dataset)[sapply(per_dataset, is.numeric)], "data_type")]
per_dataset <- rbind(per_dataset, total, fill = TRUE)
per_dataset[, pct_kept := round(100 * cells_kept / cells_in, 1)]
setcolorder(per_dataset, c("dataset", "data_type", "samples", "barcodes_in", "cells_in", "cells_kept", "pct_kept"))

ct_long <- cells_all[, .N, by = .(dataset, sample_id, cell_label)][order(dataset, sample_id, -N)]

by_dataset_matrix <- function(col) {
  m <- dcast(cells_all[, .N, by = c("dataset", col)], as.formula(paste(col, "~ dataset")),
             value.var = "N", fill = 0)
  m[, total := rowSums(.SD), .SDcols = -col]
  m[, pct_of_all := round(100 * total / sum(total), 2)]
  m[order(-total)]
}
ct_by_ds  <- by_dataset_matrix("cell_label")
lin_by_ds <- by_dataset_matrix("cell_lineage")

mal_by_sample <- dcast(cells_all[, .N, by = .(dataset, sample_id, cnv_status)],
                       dataset + sample_id ~ cnv_status, value.var = "N", fill = 0)

fwrite(qc_all,        file.path(out_dir, "per_sample_qc.csv"))
fwrite(per_dataset,   file.path(out_dir, "per_dataset_totals.csv"))
fwrite(ct_long,       file.path(out_dir, "cell_types_long.csv"))
fwrite(ct_by_ds,      file.path(out_dir, "cell_types_by_dataset.csv"))
fwrite(lin_by_ds,     file.path(out_dir, "lineages_by_dataset.csv"))
fwrite(mal_by_sample, file.path(out_dir, "malignant_by_sample.csv"))

# ---- 4. plots (optional) ----------------------------------------------------
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  pd <- per_dataset[dataset != "TOTAL" & !is.na(cells_in)]   # bulk has no cells
  pd[data_type != "scRNA-seq", dataset := paste0(dataset, " (", data_type, ")")]
  # kept + one segment per removal reason (reasons are exclusive: first failing filter)
  kept_long <- melt(pd[, c("dataset", "cells_kept", removal_cols), with = FALSE],
                    id.vars = "dataset", variable.name = "what", value.name = "n")
  kept_long[, what := as.character(what)]
  kept_long[what == "cells_kept", what := "kept"]
  used_reasons <- kept_long[what != "kept", .(n = sum(n, na.rm = TRUE)), by = what][n > 0, what]
  kept_long <- kept_long[what %in% c("kept", used_reasons)]
  reason_labels <- c(kept = "kept", low_counts = "removed: low counts", high_counts = "removed: high counts",
                     low_features = "removed: low genes", high_features = "removed: high genes",
                     high_mito = "removed: high mito %", doublets = "removed: doublet",
                     high_contamination = "removed: high ambient RNA",
                     high_control = "removed: high control probes (Xenium)",
                  reason_not_recorded = "removed: reason not recorded")
  reason_colors <- c(kept = "#2b6cb0", low_counts = "#f6ad55", high_counts = "#dd6b20",
                     low_features = "#fbd38d", high_features = "#9c4221",
                     high_mito = "#e53e3e", doublets = "#805ad5",
                     high_contamination = "#38a169", high_control = "#718096", reason_not_recorded = "#cbd5e0")
  kept_long[, what := factor(what, levels = c(rev(used_reasons), "kept"))]
  p1 <- ggplot(kept_long, aes(reorder(dataset, n, sum), n, fill = what)) +
    geom_col() + coord_flip() +
    scale_fill_manual(values = reason_colors[c("kept", used_reasons)],
                      labels = reason_labels[c("kept", used_reasons)],
                      breaks = c("kept", used_reasons)) +
    scale_y_continuous(labels = scales::comma) +
    labs(x = NULL, y = "cells", fill = NULL,
         title = sprintf("Cells kept after QC: %s of %s (%.1f%%)",
                         format(total$cells_kept, big.mark = ","), format(total$cells_in, big.mark = ","),
                         100 * total$cells_kept / total$cells_in),
         caption = if (nrow(bulk_all)) paste("Not shown (bulk RNA-seq, no cells):",
                                             paste(bulk_all$dataset, collapse = ", "))) +
    theme_minimal(base_size = 12)
  ggsave(file.path(out_dir, "plot_cells_kept.png"), p1, width = 10, height = 5, dpi = 150, bg = "white")

  lin <- merge(cells_all[, .N, by = .(dataset, cell_lineage)], unique(qc_all[, .(dataset, data_type)]), by = "dataset")
  lin[data_type != "scRNA-seq", dataset := paste0(dataset, " (", data_type, ")")]
  lin[, data_type := NULL]
  top <- lin[, .(n = sum(N)), by = cell_lineage][order(-n)][seq_len(min(.N, 11)), cell_lineage]
  lin[!cell_lineage %in% top, cell_lineage := "Other"]
  lin <- lin[, .(N = sum(N)), by = .(dataset, cell_lineage)]
  lin[, cell_lineage := factor(cell_lineage, levels = c(top, "Other"))]
  p2 <- ggplot(lin, aes(dataset, N, fill = cell_lineage)) +
    geom_col(position = "fill") + coord_flip() +
    scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = "share of kept cells", fill = "lineage",
         title = "Cell lineage composition per dataset") +
    theme_minimal(base_size = 12)
  ggsave(file.path(out_dir, "plot_lineage_composition.png"), p2, width = 9, height = 4.5, dpi = 150, bg = "white")
}

# ---- 5. console report ------------------------------------------------------
options(width = 200)
fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)
cat("\n================ results: all datasets ================\n")
types <- per_dataset[dataset != "TOTAL", .(n = .N, samples = sum(samples)), by = data_type]
cat(sprintf("Datasets: %d (%s)\n", nrow(per_dataset) - 1,
            paste(sprintf("%d %s, %d samples", types$n, types$data_type, types$samples), collapse = "; ")))
cat(sprintf("Cells (scRNA-seq + Xenium): in %s, kept %s (%.1f%%)\n",
            fmt(total$cells_in), fmt(total$cells_kept), 100 * total$cells_kept / total$cells_in))
cat("\nWhy cells were removed (a cell can only be counted once, first failing filter):\n")
rem <- unlist(total[, ..removal_cols])
for (r in names(rem)) cat(sprintf("  %-20s %10s\n", r, fmt(rem[[r]])))
cat("\nPer dataset:\n")
print(per_dataset[, c("dataset", "data_type", "samples", "cells_in", "cells_kept", "pct_kept",
                      intersect(c("malignant", "normal", "normal (reference)", "not run", "note"), names(per_dataset))),
                  with = FALSE], row.names = FALSE, na.print = "")
cat("\nTop cell types (kept cells, all datasets):\n")
print(head(ct_by_ds[, .(cell_label, total, pct_of_all)], 15), row.names = FALSE)
if (length(skipped)) cat("\nSkipped:", paste(skipped, collapse = "; "), "\n")
if (nrow(mismatch)) {
  cat("\nWARNING: annotated cell count != cells_kept for these samples:\n")
  print(mismatch, row.names = FALSE)
}
cat("\nWrote tables and plots to:", out_dir, "\n")
