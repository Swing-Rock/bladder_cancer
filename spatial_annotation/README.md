# Spatial annotation: cell types for Visium and Xenium

This folder labels cell types in the project's spatial data using one shared bladder scRNA-seq reference:

- **Visium** (spots of ~5–10 cells): **cell2location** estimates how many cells of each type are in every spot.
- **Xenium** (single cells): **RCTD** in doublet mode gives every cell a type. It allows for a cell that picked up transcripts from its neighbour.

Both start from the same reference cells and genes, so Visium and Xenium results can be compared.

> **Work in progress.** Scripts and defaults may still change. The scripts have been tested on synthetic data built from held-out scRNA-seq cells, but not yet on the project's real Visium or Xenium samples.

```
spatial_annotation/
├── reference/                        run ONCE by the reference maintainer (team members don't need it)
│   ├── build_reference.py            picks the reference cells/genes, builds the cell2location signatures
│   └── build_rctd_reference.R        builds the RCTD reference from the same cells
├── visium_cell2location/
│   ├── export_visium_for_cell2location.R   step 1: QC'd Visium .rds -> files Python can read + config
│   └── run_cell2location.py                step 2: cell2location on every section in the config
└── xenium_rctd/
    └── run_rctd_xenium.R             RCTD on every QC'd Xenium sample
```

## Before you start

1. **QC first.** Both workflows start from a QC Explorer output folder: `visium_qc.R` for Visium, `xenium_qc.R` for Xenium. See [`../qc_explorer/README.md`](../qc_explorer/README.md).
2. **Get the reference files** (from the shared drive; they're not in GitHub). Keep them together in one folder:

   | File | Needed for |
   | --- | --- |
   | `bladder_reference_v1_signatures.csv` | Visium (cell2location) |
   | `bladder_reference_v1_rctd.rds` | Xenium (RCTD) |
   | `reference_genes.csv` | both: matches genes that have different names in your data |
   | `reference_summary.csv` | what the reference is (cells, genes, settings) |

3. **Install the software** (once):

   | Workflow | Needs |
   | --- | --- |
   | Visium | A conda environment with cell2location (see below). An NVIDIA GPU makes it much faster but isn't required. |
   | Visium export, Xenium | R ≥ 4.3 with Seurat 5, hdf5r, data.table, ggplot2 (QC Explorer's `install_packages.R` installs these) and **spacexr** from GitHub (Xenium only) |

   **cell2location environment:**

   ```bash
   conda create -n cell2loc python=3.10
   conda activate cell2loc
   pip install cell2location
   # with an NVIDIA GPU, swap in the CUDA build of PyTorch:
   pip install torch --index-url https://download.pytorch.org/whl/cu126
   ```

   Check with `python -c "import cell2location, torch; print(cell2location.__version__, torch.cuda.is_available())"`. `True` means the GPU will be used.

   **spacexr** (RCTD), in R:

   ```r
   remotes::install_github("dmcable/spacexr", build_vignettes = FALSE)
   ```

---

## Visium: cell2location

### Step 1: export the QC'd sections (R)

```bash
Rscript spatial_annotation/visium_cell2location/export_visium_for_cell2location.R datasets/<ID>/qc_output "Visium FFPE"
```

The second argument is the platform written into the config (`Visium`, `Visium FFPE`, `Visium CytAssist`, ...). It's a label only and doesn't change the model. In RStudio, set `QC_DIR` and `PLATFORM` at the top of the script and click **Source**.

The script writes:
- `cell2location_input/` (`counts.h5` + `spots.csv`) inside each section's QC folder: the kept spots' raw counts and positions.
- `<qc_output>/cell2location_config.csv`: one row per section.

### Step 2: check the config

Open `cell2location_config.csv` and check each row before running:

| Column | Default | What to set |
| --- | --- | --- |
| `n_cells_per_location` | 8 | **The expected number of cells per spot.** Estimate it from the H&E: count nuclei in a few spots in tumour and in stroma and take a typical value. It's the most important setting. cell2location treats it as a prior, so a rough value is fine. |
| `detection_alpha` | 20 | cell2location's recommended default. Use 200 only if detection is very uniform across the section, which is rare in tissue. |
| `max_epochs` | 30000 | Training length. Check the training-progress plot afterwards (below). |
| `platform`, `notes` | | Free text, copied into the outputs. |
| `input` | | Leave as written. Paths are relative to the config's folder. |

Rerunning step 1 adds new sections but keeps the rows (and your edits) already in the config.

### Step 3: run cell2location (Python)

Open `run_cell2location.py` and set **`REFERENCE_SIGNATURES`** to the path of `bladder_reference_v1_signatures.csv`. That's the only edit needed (it's in the clearly marked section at the top). Then:

```bash
conda activate cell2loc
python spatial_annotation/visium_cell2location/run_cell2location.py datasets/<ID>/qc_output/cell2location_config.csv
```

**Runtime.** Measured on a laptop GPU (RTX 3050 Ti, 4 GB): about 4 epochs per second for a 600-spot test section with ~15,000 genes, i.e. ~2 hours for 30,000 epochs. Real sections (2,000–5,000 spots) take longer. A CPU is many times slower, so for more than a couple of sections use a GPU node on Expanse. Sections that already have results are skipped (`OVERWRITE = False`), so an interrupted run picks up where it stopped.

The script also accepts an `.h5ad` as a section's `input`, if it holds raw counts in `adata.layers["counts"]` (as in the PDAC template).

### Outputs

Written to `<qc_output>/cell2location/` (set `OUTPUT_ROOT` to change):

```
cell2location/
├── summary.csv                one row per section: EVERY parameter used, genes, training result,
│                              mean cell-type proportions, runtime, software versions
├── failures.csv               sections that failed, with the error (only if any did)
├── run_info.json
└── <sample_id>/
    ├── <sample_id>_abundance_mean.csv   estimated number of cells of each type per spot  <- main result
    ├── <sample_id>_abundance_q05.csv    lower bound (5% quantile): "confidently at least this many"
    ├── <sample_id>_abundance_q95.csv    upper bound (95% quantile)
    ├── <sample_id>_proportions.csv      abundance_mean scaled to sum to 1 per spot
    ├── <sample_id>_training_progress.png   how much the model improved per 1,000 epochs (see below)
    ├── <sample_id>_training_history.csv    loss at every epoch
    ├── <sample_id>_training_blocks.csv     mean loss and % improvement per 1,000 epochs
    ├── <sample_id>_summary.csv          this section's row of summary.csv
    ├── <sample_id>_mapping_genes.txt    genes used
    ├── <sample_id>_cell2location.h5ad   everything above in one AnnData
    ├── figures/                         a spatial map per cell type, plus total cells per spot
    └── model/                           the trained model
```

Most published cell2location analyses report the **q05** abundances. They're conservative: a type that is only "maybe" present reads near 0.

### Reading the training-progress plot

`<sample_id>_training_progress.png` has two charts:

- **Top: training loss.** It should drop steeply, then flatten.
- **Bottom: % improvement per 1,000 epochs.** Each bar is how much that block of epochs lowered the loss compared with the block before. The dashed line marks 0.1%: once the bars stay below it, more training changes little.

If the last bars are still well above 0.1%, training hadn't finished. Raise `max_epochs` for that section (e.g. 50000), set `OVERWRITE = True`, and rerun it. `summary.csv` shows the same numbers in `improvement_last_block_pct` and `training_levelled_off`. Use `PROGRESS_BLOCK_EPOCHS` in the script to change the block size.

### What to expect

The test used synthetic spots: about 8 held-out scRNA-seq cells each, in three zones with different mixes. With a small test reference and only 4,000 epochs:
- Estimated cells per spot correlated with the true counts at 0.91 for epithelial and 0.87 for T cells, down to 0.62–0.65 for NK and myeloid cells.
- Proportions were off by 5 percentage points on average.
- Total cells per spot was overestimated (11 vs 8), which is common for cell2location. Rely on the relative amounts more than the absolute cell numbers.

Real sections add platform differences between scRNA-seq and Visium, so expect somewhat less.

### Not covered

**Visium HD** (e.g. GSE318916) needs binned input and isn't handled by these scripts yet.

---

## Xenium: RCTD

```bash
Rscript spatial_annotation/xenium_rctd/run_rctd_xenium.R datasets/<ID>/qc_output /path/to/bladder_reference_v1_rctd.rds
```

In RStudio, set `QC_DIR` and `REFERENCE_RDS` at the top of the script and click **Source**. Keep `reference_genes.csv` in the same folder as the `.rds`.

Timing: 1.4 min for 3,000 cells on 14 cores in the test, so a whole Xenium section (~200,000 cells) should take roughly 1–2 hours. Samples that already have results are skipped (`OVERWRITE = FALSE`).

### What each cell gets

RCTD's doublet mode assigns each cell a **class**:

| `rctd_class` | Meaning | `rctd_cell_type` |
| --- | --- | --- |
| `singlet` | one cell type fits | that type |
| `doublet_certain` | a clear mix of two types (usually spillover from a neighbour) | the main type (`rctd_first_type`); the other is `rctd_second_type` |
| `doublet_uncertain` | probably a mix; the second type is unclear | the main type |
| `reject` | no type fits well | `Unassigned` |
| `not_scored` | too few transcripts to score (`UMI_min`, `counts_MIN`) | `Not scored` |

For most analyses use **`rctd_cell_type`**. For stricter work (e.g. distances between cell types), keep only `singlet` and `doublet_certain`.

### Outputs

```
<qc_output>/
├── rctd_summary.csv           one row per sample: EVERY setting used, genes shared with the reference,
│                              cells per class and per type, runtime, software versions
├── rctd_log.txt
└── <dataset>/<sample>/
    ├── <sample>.rds           rctd_* columns added to the cells' metadata (ADD_TO_RDS = TRUE)
    └── rctd/
        ├── <sample>_rctd.csv          one row per cell: rctd_cell_type, rctd_class, first/second type and
        │                              their weights, plus rctd_w_<type>: the cell's mix over all types
        ├── <sample>_rctd_results.rds  spacexr's raw results
        ├── 01_cell_type_maps.png      one small map per cell type (blue) on all other cells (grey)
        └── 02_cell_types.png          cells per RCTD class and per cell type
```

### Settings

They're in `PARAMS` at the top of the script, and every value used is written to `rctd_summary.csv`.

Xenium cells in this project are sparse: DUTRENEO has a median of 6–81 transcripts per cell. So the count thresholds are far below RCTD's defaults, which were made for Visium:

| Setting | Here | RCTD default | Meaning |
| --- | --- | --- | --- |
| `UMI_min` | 10 | 100 | cells with fewer transcripts aren't scored (matches the QC floor) |
| `counts_MIN` | 5 | 10 | ... nor cells with fewer counts in the genes RCTD uses |
| `UMI_min_sigma` | 100 | 300 | cells used to fit RCTD's noise model; lowered automatically to the sample's 90th percentile if few cells reach it |

### What to expect

On synthetic Xenium cells (377-gene panel, median 16 transcripts per cell), RCTD labelled 97% of the cells above the 10-transcript floor, and 91% of those correctly. Results came from a small test reference and no real platform differences, so real data will do somewhat worse:

- **T and NK cells** are mixed up most often (85% and 80% correct): there are few genes to separate them.
- **Doublets are hard to see in very sparse cells.** In the test, most cells with spillover were still called singlets, though usually with the right main type (72%).
- **Low-depth samples** (DUTRENEO DU17, DU18, DU20, DU23) will have more `Unassigned` and `Not scored` cells.
- **The reference has broad types only:** Epithelial, T, NK, B, Plasma, Myeloid, Mast, Fibroblasts, Smooth muscle, Endothelial. A gene panel can't separate malignant from normal epithelium or most T-cell states.

**A real-data check:** GSE345644 comes with the authors' own cell labels (`cells_barcodes_labels.csv.gz`). Comparing RCTD's labels with them is the best accuracy check available.

---

## The reference (maintainer only)

Built from `scRNA_merging/_merged_scRNA/scRNA_merged_harmony.h5ad`: 321,394 cells from 71 samples and 6 datasets, with raw counts. Run in the `cell2loc` environment, from `spatial_annotation/reference/`:

```bash
python build_reference.py          # ~42 min on a laptop GPU (RTX 3050 Ti); writes the shared files and the cell2location signatures
Rscript build_rctd_reference.R     # a few minutes; writes bladder_reference_v1_rctd.rds
```

The outputs go to `scRNA_merging/_merged_scRNA/spatial_reference_v1/`, which git ignores. Copy the four files listed under [Before you start](#before-you-start) to the shared drive.

How it's made, and why:

- **Labels:** `cell_type` (10 broad types; `Unresolved` left out).
- **Cells:** at most 10,000 per type, chosen at random, so each type keeps its mix of datasets and patients. Both methods use the same cells (`reference_cells.csv`).
- **Genes some datasets didn't measure.** The merged object stores them as 0 for that dataset's cells.
  - Where the same cell type expresses the gene in the other datasets (≥5% of cells), those zeros are wrong, so the gene is dropped from both references (`excluded_genes_unmeasured.csv`).
  - The main case is GSE149652 (sorted T cells), which has no TCR genes. The rest are mostly lncRNAs and genes stored under an older name in one dataset.
  - Panel genes affected: 4 on DUTRENEO's panel (TRAC, PECAM1, CXCL9, FBLN1), 5 on GSE345644's and 26 on the 5K panel.
- **Mitochondrial genes** are dropped.
- **cell2location model:**
  - Batch is the sample (`dataset:sample`), and the dataset is a technical covariate, so each dataset's gene-level detection differences are modelled rather than mistaken for cell-type differences.
  - It trains for 250 epochs. `reference_training_progress.png` shows whether that was enough.
- **Gene names:** signatures and the RCTD reference use gene symbols. `reference_genes.csv` lists other names (older symbols, Ensembl IDs), so genes named differently in a spatial dataset still match.

`reference_summary.csv` (and `rctd_reference_summary.csv`) record every setting, the number of cells and genes at each step, training results, and the MD5 checksum of the outputs. Each team member's `summary.csv` also records the MD5 of the reference they used, so mismatched references show up.

---

## Troubleshooting

| Message | Fix |
| --- | --- |
| `Reference signature file not found` | Set `REFERENCE_SIGNATURES` in `run_cell2location.py`. |
| `counts.h5 not found ... Run export_visium_for_cell2location.R first` | Run step 1, or check the `input` paths in the config. |
| `only N shared non-mitochondrial genes` | The section's gene names don't match the reference's symbols, e.g. Ensembl IDs. Rerun `visium_qc.R` with `gene_column = 2`. |
| `more than 0.1% of non-zero values ... are fractional` | The input isn't raw counts. Export from the QC `.rds`, not from a normalised object. |
| `OMP: Error #15 ... libiomp5md.dll` (Windows) | Two copies of OpenMP are loaded; usually it's from running in the Anaconda base environment. Use the `cell2loc` environment. |
| `only N genes shared with the reference` (RCTD) | The Xenium object's genes aren't gene symbols. |
| Very many `Not scored` cells | The sample is very sparse. Check `median_transcripts_per_cell` in `rctd_summary.csv`. Lowering `UMI_min` scores more cells but with less confidence. |
| RCTD stops with an error about cell types having too few cells | A reference type has fewer than `CELL_MIN_INSTANCE` cells. This doesn't happen with the shared reference. |
