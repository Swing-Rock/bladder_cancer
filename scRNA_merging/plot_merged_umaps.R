# plot_merged_umaps.R
# -----------------------------------------------------------------------------
# Redraws the UMAPs of the merged object made by merge_scrna.R, without
# re-running the merge.
#
#   Rscript plot_merged_umaps.R                 # default point size
#   Rscript plot_merged_umaps.R 5               # bigger points
#   Rscript plot_merged_umaps.R 5 <merged_dir>  # another output folder
#
# Writes into the merged folder:
#   01_umap_unintegrated_by_dataset.png, 02_umap_harmony_by_dataset.png,
#   03_umap_before_after_by_dataset.png, 04_umap_before_after_by_prior_lineage.png
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({ library(Seurat); library(BPCells); library(ggplot2); library(patchwork) })

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
args <- commandArgs(trailingOnly = TRUE)
PT_SIZE <- if (length(args) >= 1) as.numeric(args[1]) else 3
# When sourced from merge_scrna.R, `obj`, `out` and `BATCH` already exist and are used as is.
if (!exists("out")) out <- if (length(args) >= 2) args[2] else file.path(here, "_merged_scRNA")
if (!exists("obj")) obj <- readRDS(file.path(out, "scRNA_merged_harmony.rds"))
# Harmony batch: from merge_scrna.R when sourced, otherwise from the last run in merge_log.txt
batch <- if (exists("BATCH")) BATCH else {
  lg <- file.path(out, "merge_log.txt")
  h <- if (file.exists(lg)) grep("Harmony on PCs.*batch = ", readLines(lg), value = TRUE) else character()
  if (length(h)) sub(".*batch = ([^ ]+).*", "\\1", h[length(h)]) else "unknown"
}

theme_u <- theme(plot.title = element_text(face = "bold"), axis.text = element_blank(),
                 axis.ticks = element_blank(), legend.text = element_text(size = 11))
big_keys <- guides(colour = guide_legend(override.aes = list(size = 4)))
n_cells <- format(ncol(obj), big.mark = ",")
# raster = TRUE draws the 370k points as one image; pt.size is the dot size in that image
dp <- function(red, by, title) DimPlot(obj, reduction = red, group.by = by, shuffle = TRUE, raster = TRUE,
                                       raster.dpi = c(1000, 1000), pt.size = PT_SIZE, seed = 1) +
  ggtitle(title) + theme_u + big_keys

tab <- table(obj$dataset)
ds_lab <- paste0(names(tab), " (", format(as.integer(tab), big.mark = ",", trim = TRUE), ")")
obj$dataset_n <- factor(ds_lab[match(obj$dataset, names(tab))], levels = ds_lab)

p_before <- dp("umap_unintegrated", "dataset_n", sprintf("Before integration (%s cells)", n_cells))
p_after  <- dp("umap_harmony", "dataset_n", sprintf("After Harmony (batch = %s)", batch))
ggsave(file.path(out, "01_umap_unintegrated_by_dataset.png"), p_before, width = 9, height = 7, dpi = 150, bg = "white")
ggsave(file.path(out, "02_umap_harmony_by_dataset.png"), p_after, width = 9, height = 7, dpi = 150, bg = "white")
ggsave(file.path(out, "03_umap_before_after_by_dataset.png"),
       (p_before | p_after) + plot_layout(guides = "collect"), width = 16, height = 7, dpi = 150, bg = "white")

lin <- obj$prior_cell_lineage; lin[is.na(lin) | lin == ""] <- "(no prior label)"
top <- names(sort(table(lin[lin != "(no prior label)"]), decreasing = TRUE))[1:min(11, length(unique(lin)))]
lin[!lin %in% c(top, "(no prior label)")] <- "Other"
obj$prior_lineage_plot <- factor(lin, levels = unique(c(top, "Other", "(no prior label)")))
p_l1 <- dp("umap_unintegrated", "prior_lineage_plot", "Before integration")
p_l2 <- dp("umap_harmony", "prior_lineage_plot", "After Harmony")
ggsave(file.path(out, "04_umap_before_after_by_prior_lineage.png"),
       (p_l1 | p_l2) + plot_layout(guides = "collect") +
         plot_annotation(subtitle = "Coloured by the earlier per-sample annotation (to be redone): same cell types should come together after Harmony."),
       width = 16, height = 7, dpi = 150, bg = "white")
obj$dataset_n <- NULL; obj$prior_lineage_plot <- NULL
message("UMAP plots written to ", out, " (point size ", PT_SIZE, ")")
