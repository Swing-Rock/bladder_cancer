# refine_tnk_plasma.R
# -----------------------------------------------------------------------------
# Second annotation step, run after annotate_merged.R. Refines two things the
# cluster-level labels left open:
#
#   1. Plasma clusters. GSE149652 measured no antibody (IG*) or T-cell receptor (TR*)
#      genes, so its cells can never look like plasma cells by those genes; about 1,300
#      of its low-gene-count T cells still landed in a plasma cluster. Every cell in a
#      plasma cluster that has no count for any plasma gene (MZB1, JCHAIN, TNFRSF17,
#      antibody constant genes) is taken out:
#        - with counts for T/NK genes (CD3E/D/G, CD2, CD247, IL7R, NKG7, GNLY, GZMA, CCL5,
#          KLRB1, KLRD1) -> joins the T/NK sub-clustering below
#        - with neither                                 -> cell_type "Unresolved"
#   2. T and NK cells. All cells labelled T cells or NK cells (plus those from step 1)
#      are re-clustered on their own: variable genes picked within these cells (no
#      mitochondrial, ribosomal, TCR, antibody or haemoglobin genes), PCA, Harmony by
#      patient, Louvain clusters, UMAP. Each sub-cluster is then labelled by marker
#      signatures:
#        T or NK     T core (CD3E, CD3D, CD3G) vs NK core (KLRF1, NCR1, NCAM1, FCER1G,
#                    TYROBP, SH2D1B); a lead under 0.05 is settled by SingleR (HPCA
#                    T/NK fine types on the sub-cluster's pooled counts). Both cores < 0.1
#                    -> Unresolved.
#        CD4 or CD8  CD4 + CD40LG vs CD8A + CD8B; the winner must reach 0.1 (CD8) or 0.05
#                    (CD4, whose mRNA is detected less often), else "CD4-CD8-"
#        state       proliferating if the cell-cycle score >= 0.25; otherwise, among the
#                    states scoring >= 0.1, the one most enriched in this sub-cluster
#                    relative to the other T sub-clusters (z-score across sub-clusters).
#                    If the runner-up is within 0.05 and also enriched (z > 0.5), both
#                    are named ("CD8 tissue-resident + exhausted").
#        NK          CD56bright (NCAM1, SELL, XCL1, KLRC1) vs CD56dim (FCGR3A, FGFBP2, CX3CR1, PRF1)
#      Scores follow annotate_merged.R: log-expression / 99th percentile in the sample,
#      capped at 1. A gene a dataset never measured counts as missing for that dataset's
#      cells (not as zero); e.g. GSE190888 has no GZMK or PDCD1.
#
#   Rscript refine_tnk_plasma.R                    # _merged_scRNA/
#   Rscript refine_tnk_plasma.R <merged_dir>
#   TNK_RESOLUTION=0.6                             Louvain resolution of the sub-clusters
#
# Adds to the object (and cell_metadata.csv):
#   cell_type_cluster        the cluster-level label from annotate_merged.R (kept as it was)
#   cell_type                updated: T/NK from the sub-clustering; moved plasma-cluster cells
#   cell_subtype             T/NK subtype (e.g. "CD8 exhausted", "NK CD56dim"); else = cell_type
#   tnk_subcluster, tnk_umap_1, tnk_umap_2   (NA outside the T/NK subset)
#   moved_from_plasma        TRUE for cells taken out of a plasma cluster
# Re-running is safe: it always starts again from cell_type_cluster. Re-running
# annotate_merged.R resets cell_type, so run this again after it.
#
# Writes to <merged_dir>/annotation/tnk_subclusters/:
#   plasma_cluster_check.csv     per plasma cluster and dataset: cells kept, moved, unresolved
#   tnk_subclusters.csv          one row per sub-cluster: size, signature scores, label, SingleR
#   tnk_embeddings.rds           PCA, Harmony and UMAP of the T/NK subset
#   01_umap_tnk_subclusters.png  02_umap_tnk_overview.png   03_tnk_marker_dotplot.png
#   04_tnk_t_vs_nk_scores.png    05_tnk_subtypes_by_dataset.png   06_tnk_prior_vs_new.png
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(Seurat); library(BPCells); library(data.table); library(Matrix)
  library(SingleR); library(celldex); library(ggplot2); library(patchwork)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
args <- commandArgs(trailingOnly = TRUE)
out  <- normalizePath(if (length(args)) args[1] else file.path(here, "_merged_scRNA"), winslash = "/")
sub_dir <- file.path(out, "annotation", "tnk_subclusters"); dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
RES <- as.numeric(Sys.getenv("TNK_RESOLUTION", "0.6"))
N_HVG <- 2000; N_PCS <- 30; DIMS <- 1:20; SEED <- 1234; BATCH <- "patient_uid"
MIN_LEAD <- 0.05; PROLIF_MIN <- 0.25; MIN_STATE <- 0.1
THREADS <- max(1L, min(12L, parallel::detectCores() - 2L))
log_file <- file.path(out, "annotation_log.txt")
say <- function(...) {
  msg <- sprintf("[%s] %s", format(Sys.time(), "%H:%M:%S"), paste0(...))
  message(msg); cat(msg, "\n", file = log_file, append = TRUE)
}
cat(sprintf("==== %s  refine_tnk_plasma.R  resolution=%s ====\n", Sys.time(), RES), file = log_file, append = TRUE)

# ---- object -----------------------------------------------------------------------
say("Loading ", file.path(out, "scRNA_merged_harmony.rds"))
obj <- readRDS(file.path(out, "scRNA_merged_harmony.rds"))
if (!"cell_type" %in% names(obj[[]])) stop("No cell_type column: run annotate_merged.R first")
if (!"cell_type_cluster" %in% names(obj[[]])) obj$cell_type_cluster <- obj$cell_type   # first run
base <- obj$cell_type_cluster
sym <- obj[["RNA"]][["symbol"]][, 1]; names(sym) <- rownames(obj)
gm <- fread(file.path(out, "gene_mapping.csv"))
shared <- gm[in_all_datasets == TRUE, gene_id]
cnt  <- LayerData(obj, layer = "counts")
norm <- LayerData(obj, layer = "data")
ds_all <- obj$dataset
id_of <- function(g) { i <- names(sym)[match(g, sym)]; unname(i[!is.na(i)]) }
col_sum <- function(ids, cells) if (length(ids)) colSums(cnt[ids, cells]) else numeric(length(cells))

# ---- 1. plasma clusters --------------------------------------------------------------
pl <- which(base == "Plasma cells")
ig_ids <- names(sym)[grepl("^IG(KC|LC[0-9]|HG[0-9]|HA[0-9]|HM|HD|HE)$", sym)]
plasma_n <- col_sum(id_of(c("MZB1", "JCHAIN", "TNFRSF17")), pl) + col_sum(ig_ids, pl)
tnk_n <- col_sum(id_of(c("CD3E", "CD3D", "CD3G", "CD2", "CD247", "IL7R", "NKG7", "GNLY", "GZMA", "CCL5", "KLRB1", "KLRD1")), pl)
move  <- pl[plasma_n == 0 & tnk_n > 0]
lowq  <- pl[plasma_n == 0 & tnk_n == 0]
pchk <- data.table(harmony_cluster = as.character(obj$harmony_cluster[pl]), dataset = ds_all[pl],
                   fate = fifelse(plasma_n > 0, "kept (plasma genes)", fifelse(tnk_n > 0, "moved to T/NK", "unresolved (neither)")))
pchk <- dcast(pchk[, .N, by = .(harmony_cluster, dataset, fate)], harmony_cluster + dataset ~ fate, value.var = "N", fill = 0)
fwrite(pchk[order(as.integer(harmony_cluster), dataset)], file.path(sub_dir, "plasma_cluster_check.csv"))
say("Plasma clusters: ", length(pl), " cells; ", length(move), " moved to T/NK, ", length(lowq),
    " unresolved (no plasma or T/NK gene counts). By dataset moved: ",
    paste(names(table(ds_all[move])), table(ds_all[move]), sep = " ", collapse = ", "))

# ---- 2. T/NK subset: variable genes, PCA, Harmony, clusters, UMAP ---------------------
tnk <- sort(c(which(base %in% c("T cells", "NK cells")), move))
cells <- colnames(obj)[tnk]
say("T/NK subset: ", format(length(tnk), big.mark = ","), " cells (",
    paste(names(table(ds_all[tnk])), format(as.integer(table(ds_all[tnk])), big.mark = ","), sep = " ", collapse = ", "), ")")

excl <- grepl("^(MT-|RP[SL][0-9]|TR[ABDG][VJC]|IG[HKL][VJC]|HB[ABDGEMQZ])", sym)
cand <- setdiff(shared, names(sym)[excl])
ranks <- list()
for (d in unique(ds_all[tnk])) {
  j <- tnk[ds_all[tnk] == d]
  if (length(j) < 200) next
  st <- matrix_stats(norm[cand, j], row_stats = "variance")$row_stats
  mu <- st["mean", ]; v <- st["variance", ]
  ok <- mu > 0.0125 & v > 0
  disp <- rep(NA_real_, length(cand)); disp[ok] <- log(v[ok] / mu[ok])
  bins <- cut(mu, breaks = 20)
  z <- ave(disp, bins, FUN = function(x) if (sum(!is.na(x)) > 1) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) else x * NA)
  z[is.na(z)] <- -Inf
  ranks[[d]] <- data.table(gene = cand, rank = frank(-z, ties.method = "first"))
}
hv <- rbindlist(ranks)[, .(n_top = sum(rank <= N_HVG), med = median(rank)), by = gene][order(-n_top, med)]
hvg <- head(hv$gene, N_HVG)
say(length(hvg), " variable genes within T/NK cells; top 30: ", paste(sym[hvg[1:30]], collapse = " "))

say("PCA (", N_PCS, " PCs)")
tmp <- file.path(sub_dir, "tmp_hvg"); if (dir.exists(tmp)) unlink(tmp, recursive = TRUE)
mat <- write_matrix_dir(convert_matrix_type(norm[hvg, tnk], "float"), tmp)
st  <- matrix_stats(mat, row_stats = "variance")$row_stats
zm  <- (mat - st["mean", ]) / sqrt(st["variance", ])
set.seed(42)
sv  <- BPCells::svds(zm, k = N_PCS)
pca <- sv$v %*% diag(sv$d); dimnames(pca) <- list(cells, paste0("tnkPC_", seq_len(N_PCS)))
rm(mat, zm); gc(verbose = FALSE)

say("Harmony on PCs ", min(DIMS), "-", max(DIMS), ", batch = ", BATCH)
mdt <- obj[[]][tnk, , drop = FALSE]
set.seed(42)
harm <- harmony::RunHarmony(pca[, DIMS], meta_data = mdt, vars_use = BATCH, ncores = THREADS, verbose = FALSE)
dimnames(harm) <- list(cells, paste0("tnkharmony_", seq_len(ncol(harm))))

say("Louvain clusters (resolution ", RES, ")")
nn <- FindNeighbors(harm, k.param = 20, verbose = FALSE)
sc <- FindClusters(nn$snn, resolution = RES, random.seed = SEED, verbose = FALSE)[, 1]
rm(nn); gc(verbose = FALSE)
sub_lev <- as.character(sort(as.integer(as.character(unique(sc)))))
subcl <- factor(as.character(sc), levels = sub_lev)
say(length(sub_lev), " T/NK sub-clusters")

say("UMAP")
set.seed(42)
um <- uwot::umap(harm, n_neighbors = 30, min_dist = 0.3, metric = "cosine",
                 n_threads = THREADS, n_sgd_threads = THREADS, verbose = FALSE)
dimnames(um) <- list(cells, c("tnkUMAP_1", "tnkUMAP_2"))
saveRDS(list(cells = cells, pca = pca, harmony = harm, umap = um, subcluster = subcl, variable_genes = hvg),
        file.path(sub_dir, "tnk_embeddings.rds"))
unlink(tmp, recursive = TRUE)

# ---- 3. signature scores ------------------------------------------------------------
SIGS <- list(
  T_core      = c("CD3E", "CD3D", "CD3G"),
  NK_core     = c("KLRF1", "NCR1", "NCAM1", "FCER1G", "TYROBP", "SH2D1B"),
  CD4         = c("CD4", "CD40LG"),
  CD8         = c("CD8A", "CD8B"),
  Proliferating = c("MKI67", "TOP2A", "TYMS", "CDK1"),
  Naive_CM    = c("CCR7", "SELL", "TCF7", "LEF1"),
  Treg        = c("FOXP3", "IL2RA", "CTLA4", "IKZF2"),
  Exhausted   = c("PDCD1", "HAVCR2", "LAG3", "TOX", "CXCL13", "TIGIT"),
  Cytotoxic   = c("GZMB", "PRF1", "GNLY", "FGFBP2", "CX3CR1"),
  GZMK_memory = c("GZMK", "EOMES", "CCL5"),
  Tissue_resident = c("ITGAE", "ZNF683", "CXCR6"),
  MAIT        = c("SLC4A10", "ZBTB16", "KLRB1", "RORC"),
  NK_CD56bright = c("NCAM1", "SELL", "XCL1", "KLRC1"),
  NK_CD56dim  = c("FCGR3A", "FGFBP2", "CX3CR1", "PRF1"))
T_STATES  <- c("Naive_CM", "Treg", "Exhausted", "Cytotoxic", "GZMK_memory", "Tissue_resident", "MAIT")
STATE_NAME <- c(Naive_CM = "naive/CM", Treg = "Treg", Exhausted = "exhausted", Cytotoxic = "cytotoxic",
                GZMK_memory = "GZMK+ memory", Tissue_resident = "tissue-resident", MAIT = "MAIT/innate-like")
sig_genes <- unique(unlist(SIGS))
g_ids <- setNames(names(sym)[match(sig_genes, sym)], sig_genes)
if (anyNA(g_ids)) say("Not in the data at all: ", paste(names(g_ids)[is.na(g_ids)], collapse = ", "))
g_ids <- g_ids[!is.na(g_ids)]
measured <- sapply(unique(ds_all), function(d) grepl(d, gm$datasets[match(g_ids, gm$gene_id)], fixed = TRUE))
rownames(measured) <- names(g_ids)
say("Genes not measured in every dataset (missing there, not zero): ",
    paste(sprintf("%s (no %s)", rownames(measured)[!apply(measured, 1, all)],
                  apply(measured[!apply(measured, 1, all), , drop = FALSE], 1, function(x) paste(colnames(measured)[!x], collapse = "/"))),
          collapse = ", "))

logx <- as.matrix(as(norm[unname(g_ids), tnk], "dgCMatrix")); rownames(logx) <- names(g_ids)
scaled <- logx
smp <- obj$sample[tnk]
for (s in unique(smp)) {
  j <- which(smp == s)
  top <- apply(logx[, j, drop = FALSE], 1, function(x) { q <- quantile(x, 0.99, names = FALSE); if (q > 0) q else max(x) })
  top[top <= 0] <- 1
  scaled[, j] <- pmin(logx[, j, drop = FALSE] / top, 1)
}
ds_t <- ds_all[tnk]
for (d in colnames(measured)) scaled[!measured[, d], ds_t == d] <- NA      # unmeasured -> missing
expressed <- logx > 0; expressed[is.na(scaled)] <- NA

idx <- split(seq_along(subcl), subcl)[sub_lev]
gene_avg <- sapply(idx, function(i) rowMeans(scaled[, i, drop = FALSE], na.rm = TRUE))           # genes x sub-clusters
gene_pct <- sapply(idx, function(i) 100 * rowMeans(expressed[, i, drop = FALSE], na.rm = TRUE))
sig_sc <- t(sapply(SIGS, function(g) colMeans(gene_avg[intersect(g, rownames(gene_avg)), , drop = FALSE], na.rm = TRUE)))

# SingleR: HPCA T/NK fine types on pooled counts (genes measured in all datasets)
say("SingleR (HPCA T/NK fine types) per sub-cluster")
hpca <- HumanPrimaryCellAtlasData()
hpca <- hpca[, hpca$label.main %in% c("T_cells", "NK_cell")]
pb <- as.matrix(pseudobulk_matrix(cnt[shared, tnk], cell_groups = subcl, method = "sum"))[, sub_lev, drop = FALSE]
pb_sym <- rowsum(pb, sym[rownames(pb)])
pb_log <- log2(t(t(pb_sym) / colSums(pb_sym)) * 1e6 + 1)
common <- intersect(rownames(pb_log), rownames(hpca))
pred <- SingleR(test = pb_log[common, ], ref = hpca[common, ], labels = hpca$label.fine)
sr_fine <- setNames(pred$labels, sub_lev)

# ---- 4. label each sub-cluster -----------------------------------------------------------
lead <- sig_sc["T_core", ] - sig_sc["NK_core", ]
lineage <- ifelse(lead >= MIN_LEAD, "T cells", ifelse(lead <= -MIN_LEAD, "NK cells",
                  ifelse(grepl("^NK", sr_fine), "NK cells", "T cells")))
lin_rule <- ifelse(abs(lead) >= MIN_LEAD, "markers", "tied: SingleR")
# no T or NK signal at all (e.g. near-empty cells moved out of a plasma cluster)
empty <- sig_sc["T_core", ] < MIN_STATE & sig_sc["NK_core", ] < MIN_STATE
lineage[empty] <- "Unresolved"; lin_rule[empty] <- "no T/NK signal"
zst <- function(cols, rows) { m <- t(sig_sc[rows, cols, drop = FALSE]); if (length(cols) > 1) scale(m) else m * 0 }
label <- character(length(sub_lev)); names(label) <- sub_lev
label[empty] <- "Unresolved (no T/NK signal)"
state <- label
t_cl <- sub_lev[lineage == "T cells"]; nk_cl <- sub_lev[lineage == "NK cells"]
if (length(t_cl)) {
  zt <- zst(t_cl, T_STATES)
  for (k in t_cl) {
    raw <- sig_sc[T_STATES, k]
    z <- zt[k, ]; z[raw < MIN_STATE] <- NA           # a state must actually be expressed, not just be the least low
    o <- order(z, decreasing = TRUE, na.last = NA)
    # CD4 mRNA is detected less often than CD8A/B, hence its lower bar
    comp <- if (sig_sc["CD8", k] > sig_sc["CD4", k] && sig_sc["CD8", k] >= MIN_STATE) "CD8"
            else if (sig_sc["CD4", k] >= sig_sc["CD8", k] && sig_sc["CD4", k] >= MIN_STATE / 2) "CD4" else "CD4-CD8-"
    nm <- function(s) if (s == "MAIT") "MAIT/innate-like" else STATE_NAME[[s]]
    if (sig_sc["Proliferating", k] >= PROLIF_MIN) {
      state[k] <- "Proliferating"; label[k] <- paste(comp, "proliferating")
    } else if (!length(o)) {
      state[k] <- "unspecified"; label[k] <- paste(comp, "T (no clear state)")
    } else {
      s1 <- T_STATES[o[1]]; state[k] <- s1
      label[k] <- if (s1 == "Treg") "CD4 Treg" else if (s1 == "MAIT") "MAIT/innate-like T" else paste(comp, nm(s1))
      # near-tie: second state almost as strongly expressed and also enriched here -> name both
      if (length(o) > 1) {
        s2 <- T_STATES[o[2]]
        if (raw[[s1]] - raw[[s2]] < MIN_LEAD && z[[s2]] > 0.5) {
          state[k] <- paste(s1, s2, sep = "+")
          label[k] <- paste0(if (s1 %in% c("Treg", "MAIT") && s2 %in% c("Treg", "MAIT")) "" else paste0(comp, " "),
                             nm(s1), " + ", nm(s2))
        }
      }
    }
  }
}
for (k in nk_cl) {
  state[k] <- if (sig_sc["Proliferating", k] >= PROLIF_MIN) "Proliferating"
              else if (sig_sc["NK_CD56bright", k] > sig_sc["NK_CD56dim", k]) "NK_CD56bright" else "NK_CD56dim"
  label[k] <- c(Proliferating = "NK proliferating", NK_CD56bright = "NK CD56bright", NK_CD56dim = "NK CD56dim")[[state[k]]]
}

md <- as.data.table(obj[[]])
n_by <- md[tnk, .(n_cells = .N, top_dataset = names(sort(table(dataset), decreasing = TRUE))[1],
                  n_patients = uniqueN(patient_uid), median_genes = median(nFeature_RNA),
                  was_T = sum(cell_type_cluster == "T cells"), was_NK = sum(cell_type_cluster == "NK cells"),
                  was_plasma = sum(cell_type_cluster == "Plasma cells")), by = .(tnk_subcluster = subcl)]
sub_tab <- data.table(tnk_subcluster = sub_lev, cell_type = lineage, cell_subtype = label, lineage_rule = lin_rule,
                      t_minus_nk = round(lead, 3), singler_fine = sr_fine,
                      as.data.table(round(t(sig_sc), 3)))
sub_tab <- merge(n_by[, tnk_subcluster := as.character(tnk_subcluster)], sub_tab, by = "tnk_subcluster")[order(as.integer(tnk_subcluster))]
fwrite(sub_tab, file.path(sub_dir, "tnk_subclusters.csv"))
options(width = 250)
print(sub_tab[, .(tnk_subcluster, n_cells, top_dataset, median_genes, was_T, was_NK, was_plasma, cell_subtype, lineage_rule,
                  t_minus_nk, CD4, CD8, Proliferating, singler_fine)])

# ---- 5. write back to the object ---------------------------------------------------------
k <- match(as.character(subcl), sub_lev)
ct <- base; sty <- base
ct[tnk]  <- unname(lineage[k]); sty[tnk] <- unname(label[k])
ct[lowq] <- "Unresolved"; sty[lowq] <- "Unresolved (no plasma or T/NK genes)"
obj$cell_type <- ct
obj$cell_subtype <- sty
obj$moved_from_plasma <- seq_len(ncol(obj)) %in% c(move, lowq)
tc <- rep(NA_character_, ncol(obj)); tc[tnk] <- as.character(subcl); obj$tnk_subcluster <- tc
u1 <- u2 <- rep(NA_real_, ncol(obj)); u1[tnk] <- um[, 1]; u2[tnk] <- um[, 2]
obj$tnk_umap_1 <- u1; obj$tnk_umap_2 <- u2
obj@misc$tnk_refine <- list(resolution = RES, dims = DIMS, n_hvg = N_HVG, batch = BATCH, date = format(Sys.time()))
say("cell_type changes (cluster level -> refined): ",
    paste(capture.output({ tb <- table(cluster = base, refined = ct); print(tb[intersect(c("T cells", "NK cells", "Plasma cells"), rownames(tb)), , drop = FALSE]) }), collapse = " | "))

# agreement with the earlier per-sample labels, before and after (T/NK subset)
prior <- md$prior_cell_lineage[tnk]; prior[is.na(prior) | prior == ""] <- NA
lab <- !is.na(prior)
say(sprintf("T/NK subset vs earlier labels: cluster-level %.1f%%, refined %.1f%% agree (cells with an earlier label)",
            100 * mean(prior[lab] == base[tnk][lab]), 100 * mean(prior[lab] == ct[tnk][lab])))

# ---- 6. plots ------------------------------------------------------------------------------
theme_set(theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold"), plot.title.position = "plot"))
pd <- data.table(u1 = um[, 1], u2 = um[, 2], subcluster = subcl, subtype = sty[tnk], dataset = ds_t,
                 before = base[tnk], prior = fifelse(lab, prior, "(no prior label)"))
set.seed(1); pd <- pd[sample(.N)]
blank <- theme(axis.text = element_blank(), axis.ticks = element_blank(), panel.grid = element_blank())
sp <- function(col, title, pal = NULL) {
  p <- ggplot(pd, aes(u1, u2, colour = .data[[col]])) +
    scattermore::geom_scattermore(pointsize = 1.5, pixels = c(1200, 1200)) +
    guides(colour = guide_legend(override.aes = list(size = 4), ncol = 1)) +
    labs(title = title, x = "UMAP 1", y = "UMAP 2", colour = NULL) + blank
  if (!is.null(pal)) p + scale_colour_manual(values = pal) else p
}
cent <- pd[, .(u1 = median(u1), u2 = median(u2)), by = subcluster]
cent[, lab := paste0(subcluster, ": ", label[as.character(subcluster)])]
p1 <- ggplot(pd, aes(u1, u2, colour = subcluster)) +
  scattermore::geom_scattermore(pointsize = 1.5, pixels = c(1400, 1400)) +
  geom_label(data = cent, aes(label = lab), colour = "black", size = 2.8, label.padding = unit(0.12, "lines")) +
  labs(title = sprintf("T/NK cells re-clustered: %d sub-clusters (%s cells, resolution %s)",
                       length(sub_lev), format(length(tnk), big.mark = ","), RES), x = "UMAP 1", y = "UMAP 2") +
  theme(legend.position = "none") + blank
ggsave(file.path(sub_dir, "01_umap_tnk_subclusters.png"), p1, width = 11, height = 9, dpi = 150, bg = "white")

subtypes <- sort(unique(pd$subtype))
pal_sub <- setNames(scales::hue_pal()(length(subtypes)), subtypes)
p2 <- (sp("subtype", "Refined subtype", pal_sub) | sp("dataset", "Dataset") | sp("before", "Cluster-level label before")) +
  plot_annotation(subtitle = "Same T/NK UMAP in all three panels. Before = annotate_merged.R's label (plasma = cells moved out of a plasma cluster).")
ggsave(file.path(sub_dir, "02_umap_tnk_overview.png"), p2, width = 24, height = 7.5, dpi = 150, bg = "white")

# 03 dot plot: signature genes x sub-clusters
ord_cl <- sub_tab[order(cell_type, cell_subtype, -n_cells), tnk_subcluster]
ylab <- setNames(sprintf("%s: %s (%s)", sub_tab$tnk_subcluster, sub_tab$cell_subtype, format(sub_tab$n_cells, big.mark = ",", trim = TRUE)),
                 sub_tab$tnk_subcluster)
dot_sigs <- SIGS[c("T_core", "NK_core", "CD4", "CD8", "Naive_CM", "Treg", "Exhausted", "Cytotoxic", "GZMK_memory",
                   "Tissue_resident", "MAIT", "Proliferating", "NK_CD56bright")]
gene_ord <- unique(unlist(lapply(dot_sigs, intersect, rownames(gene_avg))))
dot <- data.table(gene = rep(rownames(gene_avg), ncol(gene_avg)), sub = rep(colnames(gene_avg), each = nrow(gene_avg)),
                  avg = as.vector(gene_avg), pct = as.vector(gene_pct))[gene %in% gene_ord]
dot[, gene := factor(gene, levels = gene_ord)]
dot[, sub := factor(ylab[sub], levels = rev(ylab[ord_cl]))]
grp <- rbindlist(lapply(names(dot_sigs), function(s) data.table(gene = intersect(dot_sigs[[s]], gene_ord), sig = s)))
grp <- grp[!duplicated(gene)][, gene := factor(gene, levels = gene_ord)]
dot <- merge(dot, grp, by = "gene"); dot[, sig := factor(sig, levels = names(dot_sigs))]
p3 <- ggplot(dot, aes(gene, sub)) +
  geom_point(aes(size = pct, colour = avg)) +
  facet_grid(. ~ sig, scales = "free_x", space = "free_x") +
  scale_size_area(max_size = 5, name = "% cells\nexpressing") +
  scale_colour_gradient(low = "grey90", high = "#c53030", name = "mean scaled\nexpression") +
  labs(x = NULL, y = NULL, title = "Signature genes by T/NK sub-cluster",
       subtitle = "Rows: sub-cluster: refined subtype (cells). Genes a dataset never measured are left out for that dataset's cells.") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8), strip.text = element_text(size = 8, face = "bold"),
        panel.spacing = unit(0.2, "lines"))
ggsave(file.path(sub_dir, "03_tnk_marker_dotplot.png"), p3, width = 20, height = 0.3 * length(sub_lev) + 3, dpi = 150, bg = "white")

# 04 T core vs NK core per sub-cluster
p4 <- ggplot(sub_tab, aes(NK_core, T_core)) +
  geom_abline(slope = 1, intercept = c(-MIN_LEAD, 0, MIN_LEAD), linetype = c("dotted", "dashed", "dotted"), colour = "grey50") +
  geom_point(aes(size = n_cells, colour = cell_type), alpha = 0.7) +
  ggrepel::geom_text_repel(aes(label = paste0(tnk_subcluster, ": ", cell_subtype)), size = 3, max.overlaps = 50) +
  scale_size_area(max_size = 12, labels = scales::comma) +
  labs(x = "NK core score (KLRF1, NCR1, NCAM1, FCER1G, TYROBP, SH2D1B)", y = "T core score (CD3E, CD3D, CD3G)",
       title = "T or NK? Each sub-cluster's core scores",
       subtitle = "Above the dashed line = T cells. Between the dotted lines (lead < 0.05) SingleR decides.", colour = NULL)
ggsave(file.path(sub_dir, "04_tnk_t_vs_nk_scores.png"), p4, width = 11, height = 9, dpi = 150, bg = "white")

# 05 subtype composition per dataset / sample description
comp <- md[tnk, .(dataset, desc = fifelse(is.na(sample_description) | sample_description == "", "(no description)", sample_description))]
comp[, subtype := sty[tnk]]
comp <- comp[, .N, by = .(grp = paste0(dataset, "\n", desc), subtype)][, pct := 100 * N / sum(N), by = grp]
comp[, grp_n := paste0(grp, "\n(", format(sum(N), big.mark = ","), ")"), by = grp]
p5 <- ggplot(comp, aes(grp_n, pct, fill = subtype)) + geom_col(width = 0.8) +
  scale_fill_manual(values = pal_sub, name = NULL) +
  labs(x = NULL, y = "% of the group's T/NK cells", title = "T/NK subtypes by dataset and sample type") +
  theme(axis.text.x = element_text(size = 8))
ggsave(file.path(sub_dir, "05_tnk_subtypes_by_dataset.png"), p5, width = max(10, 1.3 * uniqueN(comp$grp) + 3), height = 7,
       dpi = 150, bg = "white")

# 06 earlier per-sample lineage vs refined subtype
cr <- pd[, .N, by = .(prior, subtype)][, pct := 100 * N / sum(N), by = prior]
cr <- cr[prior %in% pd[, .N, by = prior][N >= 50, prior]]
p6 <- ggplot(cr, aes(factor(subtype, levels = names(sort(table(pd$subtype), decreasing = TRUE))),
                     factor(prior, levels = names(sort(table(pd$prior)))), fill = pct)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(pct >= 1, sprintf("%.0f%% (%s)", pct, format(N, big.mark = ",", trim = TRUE)), "")), size = 2.7) +
  scale_fill_gradient(low = "#f7fafc", high = "#2b6cb0", limits = c(0, 100), name = "% of row") +
  labs(x = "refined subtype", y = "earlier per-sample lineage", title = "Where the earlier T/NK labels went",
       subtitle = "Each row adds up to 100% (earlier labels with >= 50 cells in the T/NK subset).") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), panel.grid = element_blank())
ggsave(file.path(sub_dir, "06_tnk_prior_vs_new.png"), p6, width = 15, height = 0.4 * uniqueN(cr$prior) + 3.5, dpi = 150, bg = "white")

# ---- 7. save ----------------------------------------------------------------------------------
say("Saving")
saveRDS(obj, file.path(out, "scRNA_merged_harmony.rds"))
fwrite(cbind(cell = colnames(obj), as.data.table(obj[[]]),
             as.data.table(Embeddings(obj, "umap_unintegrated")), as.data.table(Embeddings(obj, "umap_harmony"))),
       file.path(out, "cell_metadata.csv"))
say("Done. Refined labels (cell_type, cell_subtype) in the object and cell_metadata.csv; plots in ", sub_dir)
