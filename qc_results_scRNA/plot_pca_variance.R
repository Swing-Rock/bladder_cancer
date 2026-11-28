# plot_pca_variance.R
# -----------------------------------------------------------------------------
# How much of the variation in the data each principal component captures, for the
# merged object made by merge_scrna.R. Use it to judge how many PCs are worth keeping.
#
#   Rscript plot_pca_variance.R                 # _merged_scRNA/
#   Rscript plot_pca_variance.R <merged_dir>
#
# The PCA was run on the 2,000 variable genes, each scaled to variance 1, so the total
# variance is 2,000 and PC k explains  var(PC_k scores) / 2,000.
#
# Writes into the merged folder:
#   05_pca_variance_explained.png   per-PC % (elbow plot) and cumulative %
#   pca_variance_explained.csv
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({ library(Seurat); library(BPCells); library(ggplot2); library(patchwork); library(data.table) })

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
here <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg))) else getwd()
args <- commandArgs(trailingOnly = TRUE)
# When sourced from merge_scrna.R, `obj`, `out` and `DIMS` already exist and are used as is.
if (!exists("out")) out <- if (length(args) >= 1) args[1] else file.path(here, "_merged_scRNA")
if (!exists("obj")) obj <- readRDS(file.path(out, "scRNA_merged_harmony.rds"))
used <- if (exists("DIMS")) max(DIMS) else 30

emb <- Embeddings(obj, "pca")
n_genes <- nrow(Loadings(obj[["pca"]]))          # scaled variable genes: total variance = n_genes
pv <- data.table(pc = seq_len(ncol(emb)), variance = apply(emb, 2, var))
pv[, pct := 100 * variance / n_genes]
pv[, cum_pct := cumsum(pct)]
pv[, gain_pct := pct]                             # what adding this PC adds
fwrite(pv[, .(pc, pct_variance_explained = round(pct, 3), cumulative_pct = round(cum_pct, 2))],
       file.path(out, "pca_variance_explained.csv"))

at_used <- pv[pc == used]
last <- pv[.N]
theme_p <- theme_minimal(base_size = 12) + theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())
col_used <- "#2b6cb0"; col_rest <- "#a0aec0"
pv[, kept := pc <= used]

p1 <- ggplot(pv, aes(pc, pct)) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = kept), size = 2.4) +
  geom_vline(xintercept = used + 0.5, linetype = "dashed", colour = "grey30") +
  annotate("text", x = used + 1, y = max(pv$pct), hjust = 0, size = 3.6, colour = "grey25",
           label = sprintf("PCs 1-%d used for\nHarmony and UMAP", used)) +
  scale_colour_manual(values = c(`TRUE` = col_used, `FALSE` = col_rest), guide = "none") +
  scale_x_continuous(breaks = c(1, seq(5, max(pv$pc), 5))) +
  labs(x = "principal component", y = "% of variance explained by this PC",
       title = "Variance added by each PC (elbow plot)",
       subtitle = "Where the curve flattens, extra PCs mostly add noise.") + theme_p

p2 <- ggplot(pv, aes(pc, cum_pct)) +
  geom_line(colour = "grey60") +
  geom_point(aes(colour = kept), size = 2.4) +
  geom_vline(xintercept = used + 0.5, linetype = "dashed", colour = "grey30") +
  annotate("label", x = used, y = at_used$cum_pct, hjust = 1.08, vjust = -0.4, size = 3.6, linewidth = 0,
           label = sprintf("PCs 1-%d: %.1f%%", used, at_used$cum_pct)) +
  annotate("label", x = last$pc, y = last$cum_pct, hjust = 1, vjust = -0.6, size = 3.6, linewidth = 0,
           label = sprintf("all %d PCs: %.1f%%", last$pc, last$cum_pct)) +
  scale_colour_manual(values = c(`TRUE` = col_used, `FALSE` = col_rest), guide = "none") +
  scale_x_continuous(breaks = c(1, seq(5, max(pv$pc), 5))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.12))) +
  labs(x = "principal component", y = "cumulative % of variance explained",
       title = "Total variance captured as PCs are added",
       subtitle = sprintf("Out of the variation in the %s scaled variable genes.", format(n_genes, big.mark = ","))) + theme_p

ggsave(file.path(out, "05_pca_variance_explained.png"), p1 | p2, width = 15, height = 6, dpi = 150, bg = "white")
message(sprintf("PCA variance plot written to %s (PCs 1-%d: %.1f%%, all %d: %.1f%%)",
                out, used, at_used$cum_pct, last$pc, last$cum_pct))
