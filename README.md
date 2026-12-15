# Bladder cancer project: analysis code

This repository holds the shared analysis code for the bladder cancer project, which uses single-cell RNA-seq (scRNA-seq), Xenium and Visium spatial transcriptomics data.

> **Work in progress.** Code is added as the project moves forward, so expect folders, scripts and conventions to change. Each folder has its own README describing what's there and how to run it.

## How the folders fit together

The folders are numbered in the order the data goes through them:

```
1_qc_explorer/         QC and per-sample annotation of every dataset (scRNA-seq, Visium, Xenium)
        │  QC'd scRNA-seq samples            QC'd Visium / Xenium samples
        ▼                                            │
2_scRNA_merging/       merge all scRNA-seq datasets  │
                       into one annotated reference  │
        │  merged reference (.h5ad)                  │
        ▼                                            ▼
3_spatial_annotation/  cell types for Visium (cell2location) and Xenium (RCTD),
                       using the merged scRNA-seq reference
```

| Folder | What it does | Start here |
| --- | --- | --- |
| [`1_qc_explorer/`](1_qc_explorer/) | Quality control, doublet removal, cell-type annotation and malignant-cell calls, the same way for every dataset | [`1_qc_explorer/README.md`](1_qc_explorer/README.md) |
| [`2_scRNA_merging/`](2_scRNA_merging/) | Merges all QC'd scRNA-seq samples, integrates them with Harmony, re-annotates the merged object and exports it as `.h5ad` | [`2_scRNA_merging/README.md`](2_scRNA_merging/README.md) |
| [`3_spatial_annotation/`](3_spatial_annotation/) | Builds the spatial reference from the merged object, then estimates cell types per Visium spot (cell2location) and per Xenium cell (RCTD) | [`3_spatial_annotation/README.md`](3_spatial_annotation/README.md) |

## 1. QC Explorer

[`1_qc_explorer/`](1_qc_explorer/) is the first step for every dataset: quality control and cell-type annotation, done the same way for everyone so results can be compared and merged across datasets. It has two parts that share the same code, so they always give the same results:

- **The QC app.** A point-and-click Shiny app that runs in your browser. Load a sample, a whole dataset folder or a sample sheet, look at the QC plots, set the cutoffs with sliders, and save. It records every cutoff you change from the defaults.
- **The QC scripts.** The same steps as R scripts driven by a sample sheet, for running without the app, for example on Expanse.

> **The app holds only a few samples at a time.** Everything loaded sits in your computer's memory, so the app loads up to 8 samples at once, and fewer if memory runs short. On a 16 GB laptop that's usually 4–8 scRNA-seq samples, about 8 Visium sections or 1–3 Xenium regions. For a larger dataset, either:
> - **work through it in batches in the app.** Save the samples on screen, then click *Load next batch*. *Auto-QC the rest* can finish the remaining samples with the default cutoffs once you trust them; or
> - **run the QC script** on the dataset's sample sheet, locally or on Expanse. It handles one sample at a time with no limit on how many. Copy any cutoffs you set by hand in the app into the sheet's `cutoff_*` columns.

| Step | scRNA-seq | Visium | Xenium |
| --- | --- | --- | --- |
| **QC**: per-sample filters on counts, genes and % mitochondrial reads | ✓ | ✓ | ✓ |
| Doublet removal (scDblFinder) and ambient-RNA estimation (DecontX) | ✓ | | |
| **Cell-type annotation**: SingleR and/or marker genes, per cell and per cluster | ✓ | ✓ (dominant type per spot) | ✓ |
| **Malignant-cell calls** from inferred copy-number changes (copyKAT / inferCNV) | ✓ | | |
| Cell-type proportions per spot or cell | | in `3_spatial_annotation/` | in `3_spatial_annotation/` |

Every run writes the same output layout: one QC'd Seurat object per sample, a per-cell table, QC and annotation plots, and a `samplesheet.csv` that records every setting used. Give that sheet back to the app or the scripts to reproduce the run exactly.

**Get started:** read [`1_qc_explorer/README.md`](1_qc_explorer/README.md). It covers installing the packages, where to put your data and how to run the app or the scripts.

**Other docs in `1_qc_explorer/`:**

| Read | For |
| --- | --- |
| [`Unconventional_datasets.md`](1_qc_explorer/Unconventional_datasets.md) | GEO datasets packaged unusually (GSE149652, GSE171351, GSE246011) and how to load them |
| [`app_scripts/README.md`](1_qc_explorer/app_scripts/README.md) | Using the app step by step |
| [`R_scripts/annotation/README.md`](1_qc_explorer/R_scripts/annotation/README.md) | Annotation settings, malignant-cell calls, and running copyKAT on Expanse |

## 2. scRNA-seq merging

[`2_scRNA_merging/`](2_scRNA_merging/) takes the QC Explorer output of every scRNA-seq dataset and builds **one merged, batch-corrected and re-annotated object**. It's the reference for everything downstream.

- **Current merge:** 321,394 cells from 71 samples, 41 patients and 6 datasets (dryad, GSE222315, GSE135337, GSE149652, GSE190888, GSE130001).
- **Steps:** merge (one gene ID system, unique cell names) → Harmony integration per patient → cluster-level re-annotation into 10 cell types → T/NK subtypes and plasma-cell clean-up → export to `.h5ad`.
- **Results:** `2_scRNA_merging/_merged_scRNA/merge_report.pdf` summarises the current merge and points to every figure.
- **Adding a dataset:** QC it in QC Explorer, put the output in `2_scRNA_merging/_datasets/<dataset>/`, add its samples to `samples_metadata.csv`, then rerun the scripts in the order the [README](2_scRNA_merging/README.md) gives (about 45 minutes on a laptop).

## 3. Spatial annotation

[`3_spatial_annotation/`](3_spatial_annotation/) estimates cell types in the spatial data using the merged scRNA-seq object as the reference. Both platforms use the same reference cells and genes (`bladder_reference_v1`), so their results can be compared.

| Platform | Tool | Output |
| --- | --- | --- |
| Visium | cell2location | estimated number of cells of each type per spot, with uncertainty; a training-progress plot and a `summary.csv` of every setting used |
| Xenium | RCTD (doublet mode) | one cell type per cell (or a pair for likely doublets), with confidence classes |

**Assigned Visium or Xenium samples?** Follow [`3_spatial_annotation/README.md`](3_spatial_annotation/README.md): getting the scripts, setting up the software, running the annotation and what to share, step by step.

Team members only need the reference files from the shared drive and their own QC'd samples; building the reference is done once by whoever maintains it. See [`3_spatial_annotation/README.md`](3_spatial_annotation/README.md). The scripts have been tested on synthetic data but not yet on the project's real spatial samples.

## Data stays out of git

**Never push data to this repository.** Every folder whose name starts with `_` (for example `_datasets/`, `_merged_scRNA/`) and every `datasets/` folder is ignored by git (see `.gitignore`), so keep data and results there. Only scripts, sample sheets/metadata and READMEs belong in the repository.

## Contributing

If you want editing access, message Shirley your GitHub username so she can add you as a contributor.
