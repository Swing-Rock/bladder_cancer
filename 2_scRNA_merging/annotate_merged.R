# annotate_merged.R
# -----------------------------------------------------------------------------
# Re-annotates the merged, Harmony-integrated object made by merge_scrna.R and
# compares the new labels with the earlier per-sample ones (prior_* columns).
#
#   Rscript annotate_merged.R                    # _merged_scRNA/
#   Rscript annotate_merged.R <merged_dir>
#
# Environment variables (optional):
#   ANNOT_RESOLUTION=0.5    Louvain resolution for the clusters (higher = more, smaller clusters)
#
# What it does
#   1. Clusters all cells together on the Harmony dimensions (PCs 1-30): shared nearest
#      neighbours + Louvain. Clusters therefore span patients and datasets.
#   2. Per cell: marker-gene scores with the lab's marker list (MARKERS in
#      1_qc_explorer/R_scripts/annotation/annotate_cells.R, read from that file) plus an
#      Erythroid type (HBB, HBA1/2, HBD, ALAS2, GYPA) added here, scored
#      exactly as there: each marker's log-expression / its 99th percentile in the
#      sample (capped at 1), a type's score = mean over its markers; marker_pruned is
#      NA below marker_min_score 0.1 or a lead under marker_min_delta 0.05.
#   3. Per cluster:
#        markers  the type whose markers the cluster expresses most (same rule as the lab script)
#        SingleR  HPCA (label.main) on the cluster's pooled counts, using only genes measured
#                 in every dataset (missing genes would read as zeros)
#        prior    the commonest earlier per-sample label in the cluster, and its share
#   4. Final label per cluster, as a broad lineage (LINEAGES in the lab script):
#        both methods give the same lineage            -> that lineage (agreement = agree)
#        SingleR gives a type with no lineage
#          (Tissue_stem_cells, Chondrocytes, ...), or
#          markers say Plasma/Mast cells (not in HPCA) -> the marker lineage (agreement = markers only)
#        markers' top two types are tied (lead < 0.05)
#          and SingleR picks one of them               -> the SingleR lineage (agreement = markers tied, SingleR decides)
#        they give different lineages                  -> the marker lineage, flagged (agreement = disagree):
#                                                         look at these clusters by hand
#        markers give nothing                          -> the SingleR lineage (agreement = SingleR only)
#      Malignant cells are not called here: prior_cnv_status keeps the earlier calls.
#
# Adds to the object (and cell_metadata.csv):
#   harmony_cluster, marker_label, marker_pruned, marker_score, marker_delta,
#   cluster_marker_label, cluster_singler_label, cluster_singler_delta, cluster_label_agreement,
#   cell_type (final, broad lineage), cell_type_detail (SingleR's HPCA type for the cluster)
# The neighbour graphs are not kept (they are large); FindNeighbors(reduction = "harmony",
# dims = 1:30) rebuilds them for re-clustering.
#
# Writes to <merged_dir>/annotation/:
#   cluster_annotation.csv            one row per cluster: size, labels, scores, agreement, prior majority, datasets
#   prior_vs_new_lineage.csv          cell counts, earlier lineage x new cell_type
#   agreement_by_sample.csv           share of cells whose new lineage equals the earlier one
#   01_umap_clusters.png              clusters on the Harmony UMAP
#   02_umap_prior_vs_new.png          earlier lineage vs new cell_type, same colours
#   03_prior_vs_new_heatmap.png       where each earlier lineage went (row %)
#   04_agreement_by_dataset.png       agreement per sample, grouped by dataset
#   05_marker_dotplot.png             the lab's markers by new cell_type
#   06_composition_by_dataset.png     cell-type make-up of each dataset, earlier vs new
#   07_cluster_label_check.png        per cluster: marker and SingleR lineage, agreement
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat); library(BPCells); library(data.table); library(Matrix)
  library(SingleR); library(celldex); library(ggplot2); library(patchwork)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
args <- commandArgs(trailingOnly = TRUE)
out  <- normalizePath(if (length(args)) args[1] else file.path(here, "_merged_scRNA"), winslash = "/")
ann_dir <- file.path(out, "annotation"); dir.create(ann_dir, showWarnings = FALSE)
RES <- as.numeric(Sys.getenv("ANNOT_RESOLUTION", "0.5"))
DIMS <- 1:30; SEED <- 1234
MARKER_MIN_SCORE <- 0.1; MARKER_MIN_DELTA <- 0.05
log_file <- file.path(out, "annotation_log.txt")
say <- function(...) {
  msg <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
  message(msg); cat(msg, "\n", file = log_file, append = TRUE)
}
cat(sprintf("==== %s  annotate_merged.R  resolution=%s ====\n", Sys.time(), RES), file = log_file, append = TRUE)

# ---- marker list and lineages from the lab's annotate_cells.R ------------------
lab_script <- normalizePath(file.path(here, "..", "1_qc_explorer", "R_scripts", "annotation", "annotate_cells.R"),
                            mustWork = FALSE)
if (!file.exists(lab_script)) stop("Can't find the lab's annotate_cells.R at ", lab_script)
lab_env <- new.env()
for (e in parse(lab_script)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]])[1] %in% c("MARKERS", "LINEAGES", "lineage_of")) eval(e, lab_env)
}
MARKERS <- lab_env$MARKERS
stopifnot(is.list(MARKERS), is.function(lab_env$lineage_of))
# Added here, not in the lab list: red blood cells / erythroid precursors (blood and lymph node samples)
EXTRA_MARKERS <- list(Erythroid = c("HBB", "HBA1", "HBA2", "HBD", "ALAS2", "GYPA"))
MARKERS[names(EXTRA_MARKERS)] <- EXTRA_MARKERS
say("Marker list from ", lab_script, " + ", paste(names(EXTRA_MARKERS), collapse = ", "), ": ",
    paste(names(MARKERS), collapse = ", "))

# Lineage of a label. Marker types are mapped by name first: the lab's LINEAGES regex sends
# "Mast_cells" to T cells (its T-cell pattern "T_cell", ignoring case, matches "masT_CELLs").
MARKER_LINEAGE <- c(Epithelial = "Epithelial", T_cells = "T cells", NK_cells = "NK cells", B_cells = "B cells",
                    Plasma_cells = "Plasma cells", Myeloid = "Myeloid", Mast_cells = "Mast cells",
                    Fibroblasts = "Fibroblasts", Endothelial = "Endothelial",
                    Smooth_muscle_pericytes = "Smooth muscle", Erythroid = "Erythroid")
lineage_of <- function(x) {
  x <- as.character(x)
  out <- ifelse(x %in% names(MARKER_LINEAGE), MARKER_LINEAGE[x], lab_env$lineage_of(x))
  out[grepl("erythro", x, ignore.case = TRUE)] <- "Erythroid"
  unname(out)
}

# ---- object ----------------------------------------------------------------------
say("Loading ", file.path(out, "scRNA_merged_harmony.rds"))
obj <- readRDS(file.path(out, "scRNA_merged_harmony.rds"))
sym <- obj[["RNA"]][["symbol"]][, 1]; names(sym) <- rownames(obj)
gm  <- fread(file.path(out, "gene_mapping.csv"))
shared_ids <- gm[in_all_datasets == TRUE, gene_id]

# ---- 1. clusters on Harmony ---------------------------------------------------------
prev_res <- if (is.null(obj@misc$annot_resolution)) 0.5 else obj@misc$annot_resolution   # first version saved no setting (it used 0.5)
if ("harmony_cluster" %in% names(obj[[]]) && identical(prev_res, RES)) {
  cl_lev <- levels(obj$harmony_cluster)
  say("Reusing the ", length(cl_lev), " clusters already in the object (resolution ", RES, ")")
} else {
  say("Clustering ", format(ncol(obj), big.mark = ","), " cells on Harmony dims ", min(DIMS), "-", max(DIMS),
      " (Louvain, resolution ", RES, ")")
  obj <- FindNeighbors(obj, reduction = "harmony", dims = DIMS, verbose = FALSE)
  obj <- FindClusters(obj, resolution = RES, random.seed = SEED, verbose = FALSE)
  cl_lev <- as.character(sort(as.integer(as.character(unique(obj$seurat_clusters)))))
  obj$harmony_cluster <- factor(as.character(obj$seurat_clusters), levels = cl_lev)
  obj@graphs <- list()
  obj$seurat_clusters <- NULL
  obj[[paste0("RNA_snn_res.", RES)]] <- NULL
  say(length(cl_lev), " clusters")
}
obj@misc$annot_resolution <- RES

# ---- 2. per-cell marker scores (lab rules, per sample) ---------------------------
say("Marker scores per cell")
used <- lapply(MARKERS, function(g) {
  ids <- names(sym)[match(unique(g), sym)]; ids <- ids[!is.na(ids)]
  setNames(ids, sym[ids])
})
few <- vapply(used, length, 0L) < 2
if (any(few)) say("Skipping marker types with < 2 genes in the data: ", paste(names(used)[few], collapse = ", "))
used <- used[!few]
mk_ids <- unique(unlist(used))
logexpr <- as.matrix(as(LayerData(obj, layer = "data")[mk_ids, ], "dgCMatrix"))
scaled <- logexpr
for (s in unique(obj$sample)) {                       # 99th percentile within each sample, as in the lab script
  j <- which(obj$sample == s)
  top <- apply(logexpr[, j, drop = FALSE], 1, function(x) { q <- quantile(x, 0.99, names = FALSE); if (q > 0) q else max(x) })
  top[top <= 0] <- 1
  scaled[, j] <- pmin(logexpr[, j, drop = FALSE] / top, 1)
}
scores <- t(vapply(used, function(g) colMeans(scaled[g, , drop = FALSE]), numeric(ncol(scaled))))
ord <- apply(scores, 2, order, decreasing = TRUE)
best <- rownames(scores)[ord[1, ]]
topv <- scores[cbind(ord[1, ], seq_len(ncol(scores)))]
secv <- scores[cbind(ord[2, ], seq_len(ncol(scores)))]
obj$marker_label  <- best
obj$marker_score  <- round(topv, 4)
obj$marker_delta  <- round(topv - secv, 4)
obj$marker_pruned <- ifelse(topv >= MARKER_MIN_SCORE & topv - secv >= MARKER_MIN_DELTA, best, NA_character_)

# ---- 3. per-cluster labels --------------------------------------------------------
say("Cluster labels: markers")
cl <- as.character(obj$harmony_cluster)
avg <- sapply(split(seq_along(cl), cl)[cl_lev], function(i) rowMeans(scaled[, i, drop = FALSE]))
type_sc <- t(sapply(used, function(g) colMeans(avg[g, , drop = FALSE])))         # types x clusters
cl_marker <- apply(type_sc, 2, function(x) if (max(x) >= MARKER_MIN_SCORE) rownames(type_sc)[which.max(x)] else NA_character_)
cl_marker_score <- apply(type_sc, 2, max)
cl_marker_delta <- apply(type_sc, 2, function(x) { s <- sort(x, decreasing = TRUE); s[1] - s[2] })

say("Cluster labels: SingleR (HPCA) on pooled counts")
hpca <- HumanPrimaryCellAtlasData()
pb <- pseudobulk_matrix(LayerData(obj, layer = "counts")[shared_ids, ], cell_groups = obj$harmony_cluster, method = "sum")
pb <- as.matrix(pb)[, cl_lev, drop = FALSE]
pb_sym <- rowsum(pb, sym[rownames(pb)])                                     # Ensembl -> symbol (sum duplicates)
pb_log <- log2(t(t(pb_sym) / colSums(pb_sym)) * 1e6 + 1)
common <- intersect(rownames(pb_log), rownames(hpca))
say("SingleR: ", length(common), " genes shared with HPCA")
pred <- SingleR(test = pb_log[common, ], ref = hpca[common, ], labels = hpca$label.main)
sr_scores <- pred$scores
sr_delta <- apply(sr_scores, 1, function(x) { s <- sort(x, decreasing = TRUE); s[1] - s[2] })
cl_singler <- setNames(pred$labels, cl_lev)
cl_singler_pruned <- setNames(pred$pruned.labels, cl_lev)

# prior majority and dataset make-up per cluster
md <- as.data.table(obj[[]])[, cell := colnames(obj)]
prior_maj <- md[, {
  t <- sort(table(prior_cell_label, useNA = "no"), decreasing = TRUE)
  ds <- sort(table(dataset), decreasing = TRUE)
  .(n_cells = .N,
    prior_majority = if (length(t)) names(t)[1] else NA_character_,
    prior_majority_frac = if (length(t)) round(t[[1]] / sum(t), 3) else NA_real_,
    top_dataset = names(ds)[1], top_dataset_frac = round(ds[[1]] / .N, 3),
    n_datasets = sum(ds > 0), n_patients = uniqueN(patient_uid))
}, by = harmony_cluster]

# ---- 4. final label per cluster -----------------------------------------------------
lin_marker  <- lineage_of(cl_marker)
lin_singler <- lineage_of(cl_singler_pruned)
known <- names(lab_env$LINEAGES)
HPCA_LACKS <- c("Plasma cells", "Mast cells")   # HPCA has no such type, so SingleR can't confirm or contradict them
final <- character(length(cl_lev)); agree <- character(length(cl_lev))
for (i in seq_along(cl_lev)) {
  m <- lin_marker[i]; s <- lin_singler[i]
  if (!is.na(m) && !is.na(s) && m == s)        { final[i] <- m; agree[i] <- "agree" }
  else if (!is.na(m) && cl_marker_delta[i] < MARKER_MIN_DELTA && !is.na(s) && s %in% known &&
           s %in% lineage_of(names(sort(type_sc[, i], decreasing = TRUE))[1:2]))
                                                { final[i] <- s; agree[i] <- "markers tied, SingleR decides" }
  else if (!is.na(m) && (is.na(s) || !s %in% known || m %in% HPCA_LACKS)) { final[i] <- m; agree[i] <- "markers only" }
  else if (!is.na(m))                           { final[i] <- m; agree[i] <- "disagree" }
  else if (!is.na(s))                           { final[i] <- s; agree[i] <- "SingleR only" }
  else                                          { final[i] <- "Unresolved"; agree[i] <- "neither" }
}
cl_tab <- data.table(harmony_cluster = cl_lev, cell_type = final, agreement = agree,
                     marker_label = cl_marker, marker_score = round(cl_marker_score, 3), marker_delta = round(cl_marker_delta, 3),
                     singler_label = cl_singler, singler_pruned = cl_singler_pruned, singler_delta = round(sr_delta, 3))
cl_tab <- merge(cl_tab, prior_maj[, harmony_cluster := as.character(harmony_cluster)], by = "harmony_cluster")
cl_tab <- cl_tab[order(as.integer(harmony_cluster))]
fwrite(cl_tab, file.path(ann_dir, "cluster_annotation.csv"))
say("Cluster agreement: ", paste(names(table(agree)), table(agree), sep = " ", collapse = ", "))

k <- match(cl, cl_lev)                       # unname(): a named vector would be matched to cell names
obj$cluster_marker_label    <- unname(cl_marker[k])
obj$cluster_singler_label   <- unname(cl_singler[k])
obj$cluster_singler_delta   <- unname(round(sr_delta[k], 3))
obj$cluster_label_agreement <- unname(agree[k])
obj$cell_type               <- unname(final[k])
obj$cell_type_detail        <- unname(cl_singler[k])

# ---- 5. comparison with the earlier labels -----------------------------------------
say("Comparing with the earlier labels")
md <- as.data.table(obj[[]])
md[, prior := fifelse(is.na(prior_cell_lineage) | prior_cell_lineage == "", "(no prior label)", prior_cell_lineage)]
md[, prior_lin := lineage_of(prior)]
md[, same := prior_lin == cell_type]
cross <- md[, .N, by = .(prior_lineage = prior_lin, cell_type)]
fwrite(dcast(cross, prior_lineage ~ cell_type, value.var = "N", fill = 0), file.path(ann_dir, "prior_vs_new_lineage.csv"))
agr <- md[prior != "(no prior label)", .(cells = .N, agree_pct = round(100 * mean(same), 1)), by = .(dataset, sample)]
fwrite(agr[order(dataset, sample)], file.path(ann_dir, "agreement_by_sample.csv"))
overall <- md[prior != "(no prior label)", round(100 * mean(same), 1)]
say("Earlier lineage = new cell_type for ", overall, "% of cells with an earlier label")

theme_set(theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold"), plot.title.position = "plot"))
all_types <- sort(unique(c(md$prior_lin, md$cell_type)))
pal <- setNames(scales::hue_pal()(length(all_types)), all_types)
pal[c("(no prior label)", "Unresolved")] <- c("grey75", "grey40")
umap <- Embeddings(obj, "umap_harmony")
md[, `:=`(u1 = umap[, 1], u2 = umap[, 2])]
set.seed(1); shuffled <- md[sample(.N)]
upt <- function(col, title) {
  ggplot(shuffled, aes(u1, u2, colour = .data[[col]])) +
    scattermore::geom_scattermore(pointsize = 1.2, pixels = c(1400, 1400)) +
    scale_colour_manual(values = pal, name = NULL, drop = TRUE) +
    guides(colour = guide_legend(override.aes = list(size = 4))) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2") +
    theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
}

# 01 clusters
cent <- md[, .(u1 = median(u1), u2 = median(u2)), by = harmony_cluster]
p1 <- ggplot(shuffled, aes(u1, u2, colour = harmony_cluster)) +
  scattermore::geom_scattermore(pointsize = 1.2, pixels = c(1400, 1400)) +
  geom_label(data = cent, aes(label = harmony_cluster), colour = "black", size = 3, label.padding = unit(0.12, "lines")) +
  labs(title = sprintf("%d clusters on Harmony (Louvain, resolution %s)", length(cl_lev), RES), x = "UMAP 1", y = "UMAP 2") +
  theme(legend.position = "none", axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
ggsave(file.path(ann_dir, "01_umap_clusters.png"), p1, width = 9, height = 8, dpi = 150, bg = "white")

# 02 prior vs new on the UMAP
p2 <- (upt("prior_lin", "Earlier per-sample labels (lineage)") | upt("cell_type", "New cluster-level labels")) +
  plot_annotation(subtitle = sprintf("Same cell, same colour scale. Agreement: %s%% of cells with an earlier label.", overall))
ggsave(file.path(ann_dir, "02_umap_prior_vs_new.png"), p2, width = 20, height = 8, dpi = 150, bg = "white")

# 03 where each earlier lineage went
cross[, pct := 100 * N / sum(N), by = prior_lineage]
# types found in both go first, in the same order on both axes, so matches form the diagonal
# (top left to bottom right); types only on one side follow, largest first
by_size_new <- cross[, .(n = sum(N)), by = cell_type][order(-n), cell_type]
by_size_old <- cross[, .(n = sum(N)), by = prior_lineage][order(-n), prior_lineage]
shared  <- intersect(by_size_new, by_size_old)
ord_new <- c(shared, setdiff(by_size_new, shared))
only_old <- setdiff(by_size_old, c(shared, "(no prior label)"))
ord_old <- rev(c(shared, only_old, intersect("(no prior label)", by_size_old)))   # ggplot draws the first y level at the bottom
p3 <- ggplot(cross, aes(factor(cell_type, levels = ord_new), factor(prior_lineage, levels = ord_old), fill = pct)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(pct >= 1, sprintf("%.0f%% (%s)", pct, format(N, big.mark = ",", trim = TRUE)), "")),
            size = 2.7) +
  scale_fill_gradient(low = "#f7fafc", high = "#2b6cb0", limits = c(0, 100), name = "% of row") +
  labs(x = "new cell_type (cluster level)", y = "earlier lineage (per sample)",
       title = "Where each earlier label ended up",
       subtitle = "Each row adds up to 100%: the share of that earlier label's cells in each new type.") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
ggsave(file.path(ann_dir, "03_prior_vs_new_heatmap.png"), p3, width = 15, height = 0.36 * length(ord_old) + 3,
       dpi = 150, bg = "white")

# 04 agreement per sample
agr[, sample := factor(sample, levels = agr[order(dataset, agree_pct), sample])]
p4 <- ggplot(agr, aes(agree_pct, sample, fill = dataset)) +
  geom_col() +
  geom_vline(xintercept = overall, linetype = "dashed") +
  facet_grid(dataset ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "% of cells whose new lineage matches the earlier one", y = NULL,
       title = "Agreement between earlier and new labels, per sample",
       subtitle = sprintf("Dashed line: all cells (%s%%).", overall)) +
  theme(legend.position = "none", axis.text.y = element_text(size = 7), strip.text.y = element_text(angle = 0))
ggsave(file.path(ann_dir, "04_agreement_by_dataset.png"), p4, width = 9, height = 13, dpi = 150, bg = "white")

# 05 marker dot plot by new cell_type
gene_order <- unlist(lapply(names(used), function(t) names(used[[t]])))
ct <- md$cell_type
dot <- rbindlist(lapply(split(seq_along(ct), ct), function(i) data.table(
  gene = sym[mk_ids], avg = rowMeans(scaled[, i, drop = FALSE]), pct = 100 * rowMeans(logexpr[, i, drop = FALSE] > 0))), idcol = "cell_type")
dot[, gene := factor(gene, levels = unique(gene_order))]
dot[, cell_type := factor(cell_type, levels = rev(ord_new))]
gtype <- rbindlist(lapply(names(used), function(t) data.table(gene = names(used[[t]]), type = t)))
p5 <- ggplot(dot, aes(gene, cell_type)) +
  geom_point(aes(size = pct, colour = avg)) +
  scale_size_area(max_size = 6, name = "% cells\nexpressing") +
  scale_colour_gradient(low = "grey90", high = "#c53030", name = "mean scaled\nexpression") +
  labs(x = NULL, y = NULL, title = "Lab marker genes by new cell type",
       subtitle = paste("Marker groups, left to right:", paste(names(used), collapse = ", "))) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8))
ggsave(file.path(ann_dir, "05_marker_dotplot.png"), p5, width = 16, height = 6.5, dpi = 150, bg = "white")

# 06 composition per dataset, earlier vs new
comp <- rbind(md[, .N, by = .(dataset, type = prior_lin)][, set := "earlier"],
              md[, .N, by = .(dataset, type = cell_type)][, set := "new"])
comp[, pct := 100 * N / sum(N), by = .(dataset, set)]
p6 <- ggplot(comp, aes(set, pct, fill = type)) +
  geom_col(width = 0.8) +
  facet_wrap(~ dataset, nrow = 1) +
  scale_fill_manual(values = pal, name = NULL) +
  labs(x = NULL, y = "% of the dataset's cells", title = "Cell-type make-up of each dataset: earlier vs new labels")
ggsave(file.path(ann_dir, "06_composition_by_dataset.png"), p6, width = 14, height = 6.5, dpi = 150, bg = "white")

# 07 per-cluster check
chk <- cl_tab[, .(harmony_cluster = factor(harmony_cluster, levels = rev(cl_lev)), n_cells, agreement,
                  markers = lineage_of(marker_label), SingleR = singler_label, final = cell_type,
                  prior = paste0(prior_majority, " (", round(100 * prior_majority_frac), "%)"))]
chk_long <- melt(chk, id.vars = c("harmony_cluster", "n_cells", "agreement"), variable.name = "source", value.name = "label")
agree_col <- c(agree = "#38a169", `markers only` = "#d69e2e", `markers tied, SingleR decides` = "#805ad5",
               disagree = "#e53e3e", `SingleR only` = "#3182ce", neither = "grey50")
p7 <- ggplot(chk_long, aes(source, harmony_cluster)) +
  geom_tile(data = chk_long[source == "final"], aes(fill = agreement), alpha = 0.35) +
  geom_text(aes(label = label), size = 3) +
  scale_fill_manual(values = agree_col, name = "markers vs SingleR") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = "cluster", title = "How each cluster was labelled",
       subtitle = "markers = lab marker list (lineage); SingleR = HPCA on pooled counts; prior = commonest earlier label") +
  theme(panel.grid = element_blank())
ggsave(file.path(ann_dir, "07_cluster_label_check.png"), p7, width = 13, height = max(6, 0.32 * length(cl_lev) + 2),
       dpi = 150, bg = "white")

# ---- 6. save --------------------------------------------------------------------------
say("Saving")
saveRDS(obj, file.path(out, "scRNA_merged_harmony.rds"))
fwrite(cbind(cell = colnames(obj), as.data.table(obj[[]]),
             as.data.table(Embeddings(obj, "umap_unintegrated")), as.data.table(Embeddings(obj, "umap_harmony"))),
       file.path(out, "cell_metadata.csv"))
say("Done. New labels in the object and cell_metadata.csv; plots and tables in ", ann_dir,
    ". Re-run export_h5ad.R to put the labels in the .h5ad.")
