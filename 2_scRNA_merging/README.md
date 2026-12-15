# 2_scRNA_merging: combining the scRNA-seq datasets

This folder takes the per-sample QC results from [QC Explorer](../1_qc_explorer/) for every scRNA-seq dataset and turns them into **one merged, batch-corrected and re-annotated object**:

1. **Summarise** the QC and annotation results of all datasets.
2. **Merge** all samples into one Seurat object (one gene ID system, unique cell names).
3. **Integrate** with Harmony (per patient) and draw UMAPs before and after.
4. **Re-annotate** the merged object at cluster level and compare with the earlier per-sample labels.
5. **Refine** the T/NK cells and the plasma clusters.
6. **Export** everything as one `.h5ad` file for sharing.

> **No data in git.** Only the scripts, `samples_metadata.csv` and this README are meant for the repository. Every folder starting with `_` (`_datasets/`, `_merged_scRNA/`, …) is ignored by `.gitignore`, so keep data and results there.

## Folder layout

| Path | What it is |
| --- | --- |
| `_datasets/<dataset>/` | QC Explorer output for each dataset (input to everything below) |
| `_all_datasets_summary/` | Step 1 tables and plots |
| `_merged_scRNA/` | Steps 2–6: the merged object and everything made from it |
| `_merged_scRNA_test/` | Small test merge (`MERGE_TEST=1`), safe to delete |
| `samples_metadata.csv` | One row per sample: `dataset`, `sample`, `patient`, `description`, `enrichment`, `disease_stage`, `grade`, `age`, `sex`, `treatment` (see below) |
| `*.R`, `*.py` | The scripts, described step by step below |

Datasets in `_datasets/`:

| Dataset | Samples | Cells after QC | Merged? | Notes |
| --- | ---: | ---: | --- | --- |
| dryad | 26 | 180,284 | 22 of 26 | 10 tumour (incl. multi-site), 9 normal, 3 lymph node, 4 PBMC samples; **the 4 PBMC samples are left out of the merge** |
| GSE222315 | 13 | 89,224 | yes | 9 patients, tumour + normal adjacent tissue; cells and counts from its annotation run (`annotations/`) |
| GSE135337 | 8 | 39,969 | yes | BC1–BC7 and BCN |
| GSE149652 | 22 | 27,288 | yes | sorted CD4⁺ / CD8⁺ T cells from bladder tumours (anti-PD-L1 cohort); **no TCR or antibody genes measured** |
| GSE190888 | 4 | 14,818 | yes | P1 (+ relapse), P2, P3 (cystitis glandularis) |
| GSE130001 | 2 | 3,665 | yes | 2 muscle-invasive tumours, CD45⁻ (non-immune) cells only; QC output copied straight into the dataset folder (no `qc_output/` level) |
| GSE145281 | 4 | 22,337 | **no** | renal tumour samples per GEO (lab sheet says PBMC); left out of the merge |

`samples_metadata.csv` was built from these sources:
- **dryad:** patient and sample type from its `samplesheet.csv`.
  - Age, sex, TNM stage, grade and treatment status (all treatment-naive) come from Supplementary Table 1 (`Table_S1-EJC.csv` on [Dryad](https://datadryad.org/dataset/doi:10.5061/dryad.nzs7h450j)).
  - MIBC vs NMIBC comes from the paper's Methods (Liu et al., *Commun Biol* 2025, 8:696): MIBC = P01–P04 and P07; NMIBC = P05, P06 and P09. "Normal" samples are adjacent non-malignant bladder tissue.
  - Stage and grade belong to the patient's tumour, so they also appear on that patient's normal, lymph-node and PBMC rows.
  - P08 and P10–P12 gave only normal tissue, so their stage and grade are unknown.
  - The site 2 tumours have no grade in the table; they take the site 1 grade.
  - The paper doesn't say what the two tumour sites are.
- **GSE135337, GSE190888, GSE222315:** stage or grade, age and sex from the lab's dataset spreadsheet (per-sample sheets, matched on GSM ID).
  - GEO confirms GSE222315's values and GSE190888's grades.
  - GEO has no age or sex for GSE190888.
- **GSE149652:** from the GEO sample records (titles `<group>_<Tumor|Normal>_<CD4|CD8>`):
  - tumour vs normal tissue (`description`);
  - the CD4⁺ or CD8⁺ T-cell sort (`enrichment`);
  - treatment: atezolizumab, chemotherapy or none.

  GEO has no age, sex or stage for it.
- **GSE130001:** from GEO ("Single cell RNA-seq profiling of two bladder cancer specimen"): two muscle-invasive bladder cancers, CD45-negative cells, studied for the stromal compartment. GEO gives no age, sex or grade.
- **GSE145281:** GEO lists `Tumor1`–`Tumor4` (GSM4317767–70) as **renal tumour** samples from donor1–4, with sex. They are not PBMCs, whatever the lab spreadsheet says. The dataset isn't merged.

Empty fields are unknown. Grade is known only for dryad and GSE190888, and stage for dryad, GSE135337 and GSE222315.

The merged object has **321,394 cells from 71 samples and 41 patients**: dryad 146,430, GSE222315 89,224, GSE135337 39,969, GSE149652 27,288, GSE190888 14,818 and GSE130001 3,665.

## Requirements

- **R 4.5** with Seurat 5, SeuratObject, BPCells, harmony, uwot, data.table, Matrix, org.Hs.eg.db, SingleR, celldex, ggplot2, patchwork, scattermore, ggrepel, jsonlite. Most come with QC Explorer's `install_packages.R`; BPCells installs from GitHub (`remotes::install_github("bnprks/BPCells/r")`).
- **Python with anndata and h5py** (Anaconda has both), for the `.h5ad` export only.
- **Memory:** a 16 GB laptop is enough. The ~9 GB count matrix is kept on disk by BPCells and never loaded whole.

`Rscript` isn't on the PATH on the lab laptop. Either add `C:\Program Files\R\R-4.5.2\bin` to the PATH or call it in full:

```powershell
& "C:\Program Files\R\R-4.5.2\bin\Rscript.exe" merge_scrna.R
```

Run every script from this folder. Each one finds its own location, so `Rscript <path>/script.R` from anywhere works too.

---

## Step 1: summarise all datasets — `summarize_all_scrna.R`

```powershell
Rscript summarize_all_scrna.R
```

Reads each dataset's QC summary and per-cell tables, in both output layouts QC Explorer has produced:
- **new:** `qc_output/summary.csv`
- **old:** `qc output*/all_samples_summary.csv` + `annotations/`

It totals cells in, cells kept and the reason each removed cell was removed. Writes to `_all_datasets_summary/`:

| File | Contents |
| --- | --- |
| `per_sample_qc.csv`, `per_dataset_totals.csv` | cells in / kept / removed by reason, per sample and per dataset |
| `cell_types_long.csv`, `cell_types_by_dataset.csv`, `lineages_by_dataset.csv` | earlier per-sample cell-type labels |
| `malignant_by_sample.csv` | earlier copy-number (malignant / normal) calls |
| `plot_cells_kept.png` | cells kept, and removed cells split by reason, per dataset |
| `plot_lineage_composition.png` | lineage make-up of each dataset |

For GSE222315 the kept cells are the annotated cells in `annotations/` (setting `USE_ANNOTATION`, below). Its removal reasons aren't stored in this folder, so its removed cells show as "reason not recorded".

## Step 2–3: merge and integrate — `merge_scrna.R`

```powershell
Rscript merge_scrna.R
```

| Setting (environment variable) | Default | Meaning |
| --- | --- | --- |
| `MERGE_BATCH` | `patient_uid` | what Harmony corrects for (`dataset` or `sample` also work) |
| `MERGE_EXCLUDE` | `GSE145281` | datasets to leave out, comma-separated; `""` merges everything |
| `MERGE_EXCLUDE_SAMPLES` | `^dryad/PBMC` | single samples to leave out: regular expressions matched against `<dataset>/<sample>`, comma-separated; `""` keeps every sample |
| `USE_ANNOTATION` | `GSE222315` | datasets read from their annotation objects (`annotations/<sample>/<sample>.rds`, every annotated cell) instead of their QC objects; also used by `summarize_all_scrna.R` |
| `MERGE_TEST` | unset | `1` = quick test on 1–2 samples per dataset, 400 cells each, into `_merged_scRNA_test/` |

What it does:

1. **Inputs.** Takes the cells that passed QC from each sample, as raw counts: the QC object, or for GSE222315 the annotation object. `samples_merged.csv` records where each sample came from.
2. **Unique cell names.** Every barcode becomes `<sample>_<barcode>`, so cells from different datasets can't collide.
3. **One gene ID system.** Every gene is mapped to its **Ensembl ID** with org.Hs.eg.db, in this order:
   1. Ensembl IDs are kept as they are.
   2. Current HGNC symbols are mapped to their ID.
   3. Old HGNC aliases are mapped, if the alias points to only one gene.
   4. Seurat's `.1` duplicate copies are folded back into their gene.

   Features that land on the same ID are summed. Names with no match are kept as they are; these are mostly old clone-based lncRNA names. The full table is in `gene_mapping.csv`.
4. **Patients and sample metadata.** Patient IDs come from the QC objects, or from `samples_metadata.csv` where the QC objects lack them. `patient_uid` = `<dataset>_<patient>`, so patient names can't clash across datasets. From the same file, each cell also gets `sample_description`, `enrichment`, `disease_stage`, `grade`, `age`, `sex` and `treatment`.
5. **On-disk counts.** Counts are written with BPCells to `counts_bpcells/`. **Keep that folder next to the `.rds`**, because the object reads its counts from there.
6. **Normalisation and variable genes.** Log-normalisation, then 2,000 variable genes. The genes are picked per dataset and combined across datasets, using only the 11,914 genes measured in every dataset and leaving out mitochondrial genes.
7. **PCA and UMAP before integration.** PCA with 50 PCs (`05_pca_variance_explained.png` shows how much each PC explains), then a UMAP on PCs 1–30, coloured by dataset.
8. **Harmony.** Harmony on PCs 1–30 with **batch = patient**, then UMAP again.

Earlier per-sample labels are carried over as `prior_cell_label`, `prior_cell_lineage` and `prior_cnv_status`, only to judge the integration.

Writes to `_merged_scRNA/`:

| File | Contents |
| --- | --- |
| `scRNA_merged_harmony.rds` + `counts_bpcells/` | the Seurat object: counts, lazily normalised data, `pca`, `harmony`, `umap_unintegrated`, `umap_harmony` |
| `cell_metadata.csv` | all per-cell columns plus both UMAPs |
| `gene_mapping.csv`, `variable_genes.csv`, `samples_merged.csv`, `merge_log.txt` | how genes, samples and settings were handled |
| `01`–`04_umap_*.png` | UMAPs by dataset and by earlier lineage, before and after Harmony |
| `05_pca_variance_explained.png`, `pca_variance_explained.csv` | variance explained per PC |

Redraw plots without re-merging:

```powershell
Rscript plot_merged_umaps.R 1
```

```powershell
Rscript plot_pca_variance.R
```

The number after `plot_merged_umaps.R` is the dot size (default 3).

> Don't edit `merge_scrna.R` while it is running: R reads the script as it goes.

## Step 4: re-annotate — `annotate_merged.R`

```powershell
Rscript annotate_merged.R
```

The earlier labels were made sample by sample. This step labels the merged object at **cluster level**, so the same rules apply to every dataset.

1. **Clusters.** Louvain clustering on the Harmony dimensions (resolution 0.5, `ANNOT_RESOLUTION` to change) gives 33 clusters.
2. **Per-cell marker scores.** These use the lab's marker list from `1_qc_explorer/R_scripts/annotation/annotate_cells.R`, scored the same way as there. An **Erythroid** type (HBB, HBA1/2, HBD, ALAS2, GYPA) is added, because the lab list has no red-cell type.
3. **Per-cluster labels from two methods:**
   - the marker type the cluster expresses most;
   - **SingleR** with the Human Primary Cell Atlas (HPCA) on the cluster's pooled counts, using only genes measured in every dataset.
4. **Final label** (`cell_type`):
   - Both methods agree → that lineage.
   - Plasma or mast cells → the marker label. HPCA has no plasma or mast type, so SingleR can't judge them.
   - Markers tied → SingleR decides.
   - The two methods disagree → the marker label, flagged.

Malignant cells are **not** called here. `prior_cnv_status` keeps the earlier copy-number calls.

New columns: `harmony_cluster`, `marker_label`, `marker_score`, `marker_delta`, `marker_pruned`, `cluster_marker_label`, `cluster_singler_label`, `cluster_singler_delta`, `cluster_label_agreement`, `cell_type`, `cell_type_detail`.

Writes to `_merged_scRNA/annotation/`:
- `cluster_annotation.csv`: one row per cluster, with both labels, scores and agreement.
- `prior_vs_new_lineage.csv` and `agreement_by_sample.csv`.
- Plots `01`–`07`: clusters, earlier vs new labels on the UMAP and as a heatmap, agreement per sample, marker dot plot, composition per dataset, and how each cluster was labelled.

**Result:** 9 cell types.
- 24 clusters agree.
- 5 are marker-only: two plasma clusters (12, 27), mast (15), smooth muscle (8) and one fibroblast cluster (26), which HPCA can't name.
- 4 disagree: clusters 1 and 22 (T cells by markers, NK by SingleR) and clusters 3 and 19 (Fibroblasts by markers, smooth muscle by SingleR).

84.9% of cells keep their earlier lineage. The main changes are explained by known gaps in the earlier labels:
- Smooth muscle → Fibroblasts (dryad normal samples);
- HPCA's "CMP" → Mast cells;
- B → Plasma cells;
- T ↔ NK cells. No cluster is labelled NK at this level, so step 5 sorts them out.

No Erythroid cluster forms any more. The red cells came from the dryad PBMC samples and GSE222315's QC objects, and both are now left out.

> **Lab-script bug.** In `annotate_cells.R`, `LINEAGES` sends "Mast_cells" to **T cells**: the T-cell pattern `T_cell` (case-insensitive) matches "ma**st_cell**s". `annotate_merged.R` works around it. The fix in the lab script is to put the Mast cells entry before T cells.

## Step 5: refine T/NK and plasma cells — `refine_tnk_plasma.R`

```powershell
Rscript refine_tnk_plasma.R
```

Run it **after** `annotate_merged.R`; re-running `annotate_merged.R` resets `cell_type`. Re-running this script is safe, because it always starts from `cell_type_cluster`.

**Plasma clusters.** GSE149652 measured no antibody or TCR genes. About 1,550 of its cells with few detected genes landed in plasma cluster 12 anyway, and nearly all of them have no plasma-gene counts. Every cell in a plasma cluster with no count for MZB1, JCHAIN, TNFRSF17 or an antibody constant gene is taken out:
- **with** T/NK gene counts → joins the T/NK re-clustering (1,571 cells: 1,399 from GSE149652, 92 from GSE222315, 80 from dryad);
- **without** → `Unresolved` (227 cells).

**T/NK cells.** The 103,150 T/NK cells are re-clustered on their own:
- variable genes picked within these cells only (no mito, ribosomal, TCR, antibody or haemoglobin genes);
- PCA, Harmony per patient, Louvain (`TNK_RESOLUTION`, default 0.6), UMAP.

This gives 17 sub-clusters, each labelled from signature scores:

| Question | Rule |
| --- | --- |
| T or NK? | T core (CD3E/D/G) vs NK core (KLRF1, NCR1, NCAM1, FCER1G, TYROBP, SH2D1B); a lead under 0.05 → SingleR (HPCA T/NK fine types) |
| CD4 or CD8? | CD4 + CD40LG vs CD8A + CD8B; neither high enough → "CD4-CD8-" |
| State | proliferating, if the cell-cycle score is high; otherwise the most enriched of naive/CM, Treg, exhausted, cytotoxic, GZMK+ memory, tissue-resident, MAIT. Near-ties name both. NK cells are split into CD56bright and CD56dim. |

Genes a dataset never measured (for example GZMK and PDCD1 in GSE190888) count as missing for that dataset's cells, not as zero.

New columns:
- `cell_type`: updated with the refined T/NK labels.
- `cell_type_cluster`: the step 4 label, kept as it was.
- `cell_subtype`: the T/NK subtype; for every other cell, the same as `cell_type`.
- `tnk_subcluster` and `tnk_umap_1`/`tnk_umap_2`.
- `moved_from_plasma`.

Writes to `_merged_scRNA/annotation/tnk_subclusters/`:
- `plasma_cluster_check.csv` and `tnk_subclusters.csv`;
- `tnk_embeddings.rds`: PCA, Harmony and UMAP of the subset;
- plots `01`–`06`: sub-clusters, overview UMAP, **marker dot plot (check the labels here)**, T vs NK scores, subtypes per dataset, earlier vs new.

**Result:** T/NK agreement with the earlier labels rises from 90.1% to 94.8%. Step 4 labelled every T/NK cluster as T cells. The sub-clustering finds **4,610 NK cells** (4,606 from T clusters, 4 from plasma clusters): sub-cluster 12 (CD56bright-like: XCL1, KLRC1) and sub-clusters 10 and 16 (CD56dim). Sub-cluster 10 is a near-tie between T and NK, settled by SingleR (see open issues). The plasma clean-up sends 1,567 cells to T cells, 4 to NK cells and 227 to `Unresolved`.

| T/NK subtype | Cells | Sub-clusters |
| --- | ---: | --- |
| CD4 naive/CM | 23,462 | 0, 13 |
| CD4 Treg | 17,923 | 3, 5 |
| CD8 tissue-resident | 13,677 | 1 |
| CD8 GZMK+ memory | 13,503 | 4, 9, 14, 15 |
| CD8 cytotoxic + GZMK+ memory | 13,082 | 2 |
| CD4 exhausted | 6,130 | 6 |
| MAIT/innate-like T | 4,728 | 7 |
| CD4 tissue-resident | 3,790 | 8 |
| NK CD56dim | 2,434 | 10, 16 |
| CD8 proliferating | 2,245 | 11 |
| NK CD56bright | 2,176 | 12 |

Final cell types (whole object, 321,394 cells):

| cell_type | Cells |
| --- | ---: |
| Epithelial | 107,105 |
| T cells | 98,540 |
| Myeloid | 31,750 |
| Fibroblasts | 31,016 |
| B cells | 18,758 |
| Smooth muscle | 11,109 |
| Endothelial | 9,617 |
| Plasma cells | 5,164 |
| NK cells | 4,610 |
| Mast cells | 3,498 |
| Unresolved | 227 |

## Step 6: export to .h5ad — `export_h5ad.R` (+ `export_h5ad_finish.py`)

```powershell
Rscript export_h5ad.R
```

Writes `_merged_scRNA/scRNA_merged_harmony.h5ad`, one self-contained file (~1.7 GB) that opens in scanpy without `counts_bpcells/`. The counts are streamed from disk, so memory use stays low. Set `H5AD_PYTHON` to choose the Python; otherwise Anaconda's and then the PATH's are tried.

| Slot | Contents |
| --- | --- |
| `X` | raw UMI counts (sparse, float32). **Not normalised:** run `sc.pp.normalize_total` + `sc.pp.log1p` after loading |
| `obs` | every per-cell column above |
| `var` | index = Ensembl ID; `gene_symbol`, `highly_variable`, `in_all_datasets`, `n_datasets`, `datasets` |
| `obsm` | `X_pca`, `X_harmony`, `X_umap` (after Harmony), `X_umap_unintegrated` |
| `uns` | PCA variance explained; `merge_info` (batch, PCs, excluded datasets and samples) |

```python
import scanpy as sc
a = sc.read_h5ad("scRNA_merged_harmony.h5ad")              # or backed="r" to leave X on disk
sc.pl.embedding(a, "X_umap", color=["dataset", "cell_type"])
```

> **Re-run the export after any change to the object.** The current `.h5ad` (1.7 GB) includes the refined labels and the sample metadata columns.

---

## Order to run everything from scratch

```powershell
Rscript summarize_all_scrna.R
```

```powershell
Rscript merge_scrna.R
```

```powershell
Rscript annotate_merged.R
```

```powershell
Rscript refine_tnk_plasma.R
```

```powershell
Rscript export_h5ad.R
```

`plot_merged_umaps.R` and `plot_pca_variance.R` are optional extras.

## Open issues

- **Borderline T/NK sub-cluster.** Sub-cluster 10 (2,287 cells, mostly dryad) scores almost equally on the T core (0.28) and the NK core (0.26). SingleR calls it NK, so it's labelled "NK CD56dim", and it supplies about half of the NK cells. Its strong cytotoxic and CD56dim scores fit CD56dim NK cells, probably mixed with CD8 TEMRA-like T cells. The T/NK subtype names are marker-based, so check them against `03_tnk_marker_dotplot.png` before relying on fine subtypes. "MAIT/innate-like" in sub-cluster 7 rests mostly on KLRB1.
- **Flagged clusters in step 4.** These are worth a manual look:
  - clusters 3 (28,908 cells) and 19 (1,669 cells): Fibroblasts by markers vs smooth muscle by SingleR. Only 35% of cluster 19's cells share one earlier label;
  - clusters 1 (51,043 cells) and 22 (855 cells): T by markers vs NK by SingleR; step 5 re-labels these cells;
  - cluster 23: 800 myeloid cells, where only 46% share one earlier label.
- **Malignant cells.** They haven't been re-called on the merged object yet.
