# Spatial annotation: cell types for Visium and Xenium

This folder labels cell types in the project's spatial data using one shared bladder scRNA-seq reference:

- **Visium** (spots of ~5–10 cells): **cell2location** estimates how many cells of each type are in every spot.
- **Xenium** (single cells): **RCTD** in doublet mode gives every cell a type. It allows for a cell that picked up transcripts from its neighbour.

Both start from the same reference cells and genes, so Visium and Xenium results can be compared.

> **Work in progress.** Scripts and defaults may still change. The scripts have been tested on synthetic data built from held-out scRNA-seq cells, but not yet on the project's real Visium or Xenium samples.

```
3_spatial_annotation/
├── environment.yml                   the cell2loc conda environment (Visium)
├── reference/                        run ONCE by the reference maintainer (team members don't need it)
│   ├── build_reference.py            picks the reference cells/genes, builds the cell2location signatures
│   └── build_rctd_reference.R        builds the RCTD reference from the same cells
├── visium_cell2location/
│   ├── export_visium_for_cell2location.R   Step 2a: QC'd Visium .rds -> files Python can read + config
│   └── run_cell2location.py                Step 2c: cell2location on every section in the config
└── xenium_rctd/
    └── run_rctd_xenium.R             Step 3: RCTD on every QC'd Xenium sample
```

## Overview

Everyone should already have done QC with QC Explorer ([`../1_qc_explorer/README.md`](../1_qc_explorer/README.md)). First get the latest scripts and the shared reference (Step 1). Then do Step 2 for **Visium** samples or Step 3 for **Xenium** samples, and finish with Step 4.

| Step | What | Visium | Xenium | Time (rough) |
| --- | --- | --- | --- | --- |
| 1 | Update the code and check your setup | yes | yes | 5 min |
| 2 | **Visium:** cell2location | yes | | 2+ hours per section with an NVIDIA GPU; 8+ hours on a CPU (local or Expanse) |
| 3 | **Xenium:** RCTD | | yes | 1–2 hours per sample |
| 4 | Check the results and share them | yes | yes | 15 min |

---

## Step 1. Update the code and check your setup

Get the latest scripts at the start of every session. You only need this `3_spatial_annotation` folder from the lab's GitHub repository, and you can keep it anywhere on your computer.

**If you downloaded the scripts:** download the `3_spatial_annotation` folder again (or the whole repository from GitHub: **Code → Download ZIP**) and replace your old copy, so you never run an outdated script.

**If you cloned the repository:** go into your clone and pull:

```bash
cd path/to/your/clone
git pull
```

If `git pull` says your local changes would be overwritten, you've edited a script: ask before forcing anything.

### Paths in this guide

The commands use four placeholders. Replace each one, including the `< >`, with the full path on your computer:

| Placeholder | What it is | Example |
| --- | --- | --- |
| `<spatial>` | your `3_spatial_annotation` folder | `C:/Users/you/Downloads/3_spatial_annotation` |
| `<qc_output>` | the `qc_output` folder from your QC run of one dataset (only read, never changed) | `D:/bladder/GSE12345/qc_output` |
| `<reference>` | the `spatial_reference_v1` folder downloaded from the shared drive | `C:/Users/you/spatial_reference_v1` |
| `<results>` | where you want the results; it's created if it doesn't exist | `D:/bladder/GSE12345/spatial_results` |

Put quotes around a path that contains spaces, e.g. `"C:/My Data/qc_output"`. Forward slashes work on Windows too. To paste a folder's full path, drag the folder into the terminal window.

### What `<qc_output>` should look like

It's the folder QC Explorer (`visium_qc.R` or `xenium_qc.R`) wrote, left as it was:

```
qc_output/                    <- give this folder as <qc_output>
  samplesheet.csv               settings QC used
  summary.csv
  log.txt
  GSE12345/                     one folder per dataset
    SAMPLE_A/                   one folder per sample
      SAMPLE_A.rds              the QC'd sample (required)
      SAMPLE_A_cells.csv
      qc/  ...                  plots and other QC files
    SAMPLE_B/
      SAMPLE_B.rds
      ...
```

The scripts look for files at exactly `<qc_output>/<dataset>/<sample>/<sample>.rds`, so:

- Point `<qc_output>` at the `qc_output` folder itself, not at a dataset or sample folder inside it.
- Don't rename a sample folder or its `.rds`: the two names must match. A `.rds` anywhere else is ignored.
- One `qc_output` can hold several datasets or samples; every sample in it is run.

The scripts only read `<qc_output>` and never change it: everything they make goes into the `<results>` folder you give them, wherever you keep it.

### Check you have everything

| Check | Visium | Xenium |
| --- | --- | --- |
| QC'd samples | wherever you stored your local version after QC | same |
| Reference file, in the `spatial_reference_v1` folder from the shared drive (all files kept together and unrenamed) | `bladder_reference_v1_signatures.csv` | `bladder_reference_v1_rctd.rds` |
| Software | the `cell2loc` conda environment (set up and checked at the start of Step 2) | the spacexr R package (checked at the start of Step 3) |

The `spatial_reference_v1` folder holds:

| File | Needed for |
| --- | --- |
| `bladder_reference_v1_signatures.csv` | Visium (cell2location) |
| `bladder_reference_v1_rctd.rds` | Xenium (RCTD) |
| `reference_genes.csv` | both: matches genes that have different names in your data |
| `reference_summary.csv` | what the reference is (cells, genes, settings) |

Both workflows also need R ≥ 4.3 with Seurat 5, hdf5r, data.table and ggplot2, which QC Explorer's `install_packages.R` installs.

---

## Step 2. Visium: cell2location (Visium only)

cell2location estimates how many cells of each type are in every spot.

### Before you start: the cell2loc environment

cell2location runs in its own conda environment, `cell2loc`. Use the Anaconda Prompt on Windows, or Terminal on a Mac.

**Create it (once).** If `conda` isn't recognized, install Miniconda first. Then create the environment from the `environment.yml` file in your `3_spatial_annotation` folder. It downloads about 5 GB and takes around 10 minutes:

```bash
conda env create -f <spatial>/environment.yml
```

On a Mac, first open `3_spatial_annotation/environment.yml` and delete the line starting with `--extra-index-url`. The environment works with or without an NVIDIA GPU. If `conda` says the environment already exists, you have it: skip to the next part.

**What's in it.** The file `3_spatial_annotation/environment.yml` fixes the versions the scripts were tested with, so everyone's results are comparable:

| Package | Version | What it does |
| --- | --- | --- |
| Python | 3.10 | the language everything runs in |
| cell2location | 0.1.5 | the spatial mapping model (Step 2c) |
| scvi-tools | 1.3.3 | the framework cell2location is built on (training, data loading) |
| torch (PyTorch) | 2.13.0, CUDA 12.6 build | the maths engine; uses an NVIDIA GPU if there is one, otherwise the CPU |
| anndata | 0.11.4 | the data format for cells/spots × genes |
| scanpy | 1.11.5 | single-cell utilities cell2location uses |
| numpy | 2.2.6 | numerical arrays |
| pandas | 2.3.3 | tables (configs, results CSVs) |
| h5py | latest (3.16.0 when tested) | reads the counts files exported in Step 2a |
| matplotlib | latest (3.10.9 when tested) | the plots |

These pull in their own dependencies automatically, e.g. pyro-ppl 1.9.1 (the probabilistic modelling behind cell2location), lightning 2.6.5 and scipy 1.15.3. To see exactly what you have, run `pip list` with the environment active.

**Activate it (every session).** Run this each time you open a new terminal. The prompt then starts with `(cell2loc)`:

```bash
conda activate cell2loc
```

**Check it.** This should print `0.1.5` and then `True` or `False`:

```bash
python -c "import cell2location, torch; print(cell2location.__version__, torch.cuda.is_available())"
```

`False` is fine: it only means there's no NVIDIA GPU, so cell2location runs on the CPU. An error such as `No module named cell2location` means the environment isn't active or wasn't created: run the two commands above.

### 2a. Export the QC'd sections (R)

Python can't read the Seurat `.rds` files that `visium_qc.R` saves, so this step writes each section in a form `run_cell2location.py` reads:

```bash
Rscript <spatial>/visium_cell2location/export_visium_for_cell2location.R <qc_output> <results>
```

The script writes each section's counts to `<results>/<dataset>/<sample>/cell2location_input/` (`counts.h5`: the kept spots' raw counts; `spots.csv`: their metadata and positions) and a config file, `<results>/cell2location_config.csv`, with one row per section.

An optional third argument labels the platform in the config (`Visium` by default, `Visium FFPE`, `Visium CytAssist`, ...). It's a record only and doesn't change the model. In RStudio, set `QC_DIR`, `OUT_DIR` and `PLATFORM` at the top of the script and click **Source**.

Rerunning the export adds new sections but keeps the rows (and your edits) already in the config.

### 2b. Set the parameters in the config

Open `cell2location_config.csv` and change the default parameters as needed (for example, if the paper says how many cells are in each spot, use that number instead of the default):

| Column | Default | What to set |
| --- | --- | --- |
| `n_cells_per_location` | 8 | **The expected number of cells per spot.** Use the paper's number if it gives one; otherwise estimate it from the H&E by counting nuclei in a few spots in tumour and in stroma. It's the most important setting. cell2location treats it as a prior, so a rough value is fine. |
| `detection_alpha` | 20 | cell2location's recommended default. Use 200 only if detection is very uniform across the section, which is rare in tissue. |
| `max_epochs` | 30000 | Training length. Check the training-progress plot afterwards (Step 2d). |
| `platform`, `notes` | | Free text, copied into the outputs. |
| `input` | | Leave as written. Paths are relative to the config's folder. |

Excel is fine for editing; save it as CSV.

### 2c. Run cell2location (Python)

Give the config and the reference signatures; the script itself needs no edits:

```bash
conda activate cell2loc
python <spatial>/visium_cell2location/run_cell2location.py <results>/cell2location_config.csv <reference>/bladder_reference_v1_signatures.csv
```

It runs every section in the config, one after another, and prints its progress. Most computers have no NVIDIA GPU, so it runs on the CPU: expect 8+ hours per section, longer for big sections. Start it before you leave for the day, or run it on Expanse. Keep the computer awake and plugged in. If a run is interrupted, run the same command again: finished sections are skipped (`OVERWRITE = False`).

For reference, a laptop GPU (RTX 3050 Ti, 4 GB) managed about 4 epochs per second on a 600-spot test section with ~15,000 genes, i.e. ~2 hours for 30,000 epochs. Real sections (2,000–5,000 spots) take longer.

The script also accepts an `.h5ad` as a section's `input`, if it holds raw counts in `adata.layers["counts"]` (as in the PDAC template). Setting `REFERENCE_SIGNATURES` at the top of the script instead of the 2nd argument also works, but then `git pull` may clash with your edit.

### 2d. Check that training finished

The results go next to the config, in `<results>/cell2location/`. Open `<results>/cell2location/<section>/<section>_training_progress.png`:

- **Top chart:** the loss should drop steeply and then flatten.
- **Bottom chart:** each bar is the % improvement over the previous 1,000 epochs. Once the bars stay below the dashed 0.1% line, training has finished. `summary.csv` says the same in `training_levelled_off` (`True` is good) and `improvement_last_block_pct`.
- If the last bars are still well above 0.1%, raise `max_epochs` for that section in the config (e.g. 50000), set `OVERWRITE = True` near the top of `run_cell2location.py`, and run it again. Set it back to `False` afterwards.

`PROGRESS_BLOCK_EPOCHS` in the script changes the block size.

### Visium outputs

```
<results>/cell2location/       (set OUTPUT_ROOT in the script to change)
├── summary.csv                one row per section: EVERY parameter used, genes, training result,
│                              mean cell-type proportions, runtime, software versions
├── failures.csv               sections that failed, with the error (only if any did)
├── run_info.json
└── <sample_id>/
    ├── <sample_id>_abundance_mean.csv   estimated number of cells of each type per spot
    ├── <sample_id>_abundance_q05.csv    lower bound (5% quantile): "confidently at least this many"
    ├── <sample_id>_abundance_q95.csv    upper bound (95% quantile)
    ├── <sample_id>_proportions.csv      abundance_mean scaled to sum to 1 per spot
    ├── <sample_id>_training_progress.png   how much the model improved per 1,000 epochs (Step 2d)
    ├── <sample_id>_training_history.csv    loss at every epoch
    ├── <sample_id>_training_blocks.csv     mean loss and % improvement per 1,000 epochs
    ├── <sample_id>_summary.csv          this section's row of summary.csv
    ├── <sample_id>_mapping_genes.txt    genes used
    ├── <sample_id>_cell2location.h5ad   everything above in one AnnData
    ├── figures/                         a spatial map per cell type, plus total cells per spot
    └── model/                           the trained model
```

The main results are `<section>_abundance_q05.csv` (a conservative estimate of the cells of each type per spot) and `<section>_abundance_mean.csv`. Most published cell2location analyses report the **q05** abundances: a type that is only "maybe" present reads near 0. The `figures/` folder has a map per cell type.

### What to expect (Visium)

The test used synthetic spots: about 8 held-out scRNA-seq cells each, in three zones with different mixes. With a small test reference and only 4,000 epochs:
- Estimated cells per spot correlated with the true counts at 0.91 for epithelial and 0.87 for T cells, down to 0.62–0.65 for NK and myeloid cells.
- Proportions were off by 5 percentage points on average.
- Total cells per spot was overestimated (11 vs 8), which is common for cell2location. Rely on the relative amounts more than the absolute cell numbers.

Real sections add platform differences between scRNA-seq and Visium, so expect somewhat less.

**Not covered:** **Visium HD** (e.g. GSE318916) needs binned input and isn't handled by these scripts yet.

---

## Step 3. Xenium: RCTD (Xenium only)

### Before you start: check spacexr

RCTD comes from the spacexr R package. In R (or RStudio), this should print a version number such as `2.2.1`:

```r
packageVersion("spacexr")
```

If it says there is no package called 'spacexr', install it once, then check again. On Windows, if R asks for Rtools to build the package, install Rtools from CRAN and try again.

```r
remotes::install_github("dmcable/spacexr", build_vignettes = FALSE)
```

### Run RCTD

RCTD gives every cell one cell type, allowing for cells that picked up transcripts from a neighbour:

```bash
Rscript <spatial>/xenium_rctd/run_rctd_xenium.R <qc_output> <reference>/bladder_reference_v1_rctd.rds <results>
```

It runs every QC'd sample in the folder and uses all but two of your CPU cores. A full section (~200,000 cells) takes roughly 1–2 hours (the test did 3,000 cells in 1.4 min on 14 cores). If it's interrupted, run it again: finished samples are skipped (`OVERWRITE = FALSE`). Keep `reference_genes.csv` in the same folder as the `.rds`. In RStudio, set `QC_DIR`, `REFERENCE_RDS` and `OUT_DIR` at the top of the script and click **Source**.

### What each cell gets

Each cell gets a class and a type, in `<results>/<dataset>/<sample>/rctd/<sample>_rctd.csv`. The same folder also has `<sample>_with_rctd.rds`, a copy of the QC'd object with these columns added (as large as the QC `.rds`; set `ADD_TO_RDS <- FALSE` to skip it):

| `rctd_class` | Meaning | `rctd_cell_type` |
| --- | --- | --- |
| `singlet` | one cell type fits | that type |
| `doublet_certain` | clearly a mix of two types (usually spillover from a neighbour) | the main type (`rctd_first_type`); the other is `rctd_second_type` |
| `doublet_uncertain` | probably a mix; the second type is unclear | the main type |
| `reject` | no type fits well | `Unassigned` |
| `not_scored` | too few transcripts to score (`UMI_min`, `counts_MIN`) | `Not scored` |

Use `rctd_cell_type` for most things. For stricter work (e.g. distances between cell types), keep only `singlet` and `doublet_certain`.

Check `rctd/01_cell_type_maps.png` (one map per cell type) and `02_cell_types.png`: the maps should follow the tissue structure, with epithelium in sheets and immune cells scattered or in aggregates. Very sparse samples will have many `Not scored` and `Unassigned` cells; that's expected, not an error.

### Xenium outputs

```
<results>/
├── rctd_summary.csv           one row per sample: EVERY setting used, genes shared with the reference,
│                              cells per class and per type, runtime, software versions
├── rctd_log.txt
└── <dataset>/<sample>/rctd/
    ├── <sample>_rctd.csv          one row per cell: rctd_cell_type, rctd_class, first/second type and
    │                              their weights, plus rctd_w_<type>: the cell's mix over all types
    ├── <sample>_with_rctd.rds     copy of the QC'd object with rctd_* columns added (ADD_TO_RDS = TRUE)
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

### What to expect (Xenium)

On synthetic Xenium cells (377-gene panel, median 16 transcripts per cell), RCTD labelled 97% of the cells above the 10-transcript floor, and 91% of those correctly. Results came from a small test reference and no real platform differences, so real data will do somewhat worse:

- **T and NK cells** are mixed up most often (85% and 80% correct): there are few genes to separate them.
- **Doublets are hard to see in very sparse cells.** In the test, most cells with spillover were still called singlets, though usually with the right main type (72%).
- **Low-depth samples** (DUTRENEO DU17, DU18, DU20, DU23) will have more `Unassigned` and `Not scored` cells.
- **The reference has broad types only:** Epithelial, T, NK, B, Plasma, Myeloid, Mast, Fibroblasts, Smooth muscle, Endothelial. A gene panel can't separate malignant from normal epithelium or most T-cell states.

**A real-data check:** GSE345644 comes with the authors' own cell labels (`cells_barcodes_labels.csv.gz`). Comparing RCTD's labels with them is the best accuracy check available.

---

## Step 4. Check and share your results

Before sharing, check:

- Every sample ran. Visium: there's no `failures.csv` in `<results>/cell2location/`. Xenium: the run didn't end with "N sample(s) failed", and every sample has a row in `<results>/rctd_summary.csv` (errors are in `rctd_log.txt` in the same folder).
- Visium: `training_levelled_off` is `True` for every section (Step 2d).
- The cell-type maps look like tissue, not noise.
- The `reference_md5` column is the same for everyone (it's in both summary files). That shows you used the shared reference.

Then put these on the shared drive (not on GitHub), in a folder named after your dataset:

| | Visium | Xenium |
| --- | --- | --- |
| Summary (every setting used) | `cell2location/summary.csv` | `rctd_summary.csv` |
| Per-sample results | `<section>_abundance_q05.csv`, `_abundance_mean.csv`, `_proportions.csv` | `<sample>_rctd.csv` |
| Plots | `_training_progress.png`, `figures/` | `01_cell_type_maps.png`, `02_cell_types.png` |
| QC record | `qc_output/samplesheet.csv`, `log.txt` | `qc_output/samplesheet.csv`, `log.txt` |

**Never commit data or results to GitHub.** If you keep data inside a clone of the repository, keep it under `datasets/`, which git ignores, and if `git status` lists data files, don't commit; ask first.

---

## If something goes wrong

| Message | What to do |
| --- | --- |
| Rscript is not recognized (Windows) | Use Rscript's full path in place of `Rscript`, e.g. `"C:/Program Files/R/R-4.5.2/bin/Rscript.exe"` (match your R version). |
| conda is not recognized | Use the Anaconda Prompt instead of PowerShell. |
| `OMP: Error #15 ... libiomp5md.dll` | You're in the base environment: run `conda activate cell2loc` first. |
| `Reference signature file not found` | Check the path to `bladder_reference_v1_signatures.csv` (the 2nd argument). |
| `The 2nd argument is now the results folder, not the platform` | The export now takes `<qc_output> <results>`; the platform is an optional 3rd argument. |
| `counts.h5 not found ... Run export_visium_for_cell2location.R first` | Run Step 2a first, or check the `input` paths in the config. |
| `only N shared non-mitochondrial genes` | Gene names don't match (e.g. Ensembl IDs). Rerun Visium QC with `gene_column = 2` in the sample sheet. |
| `... are fractional` | The input isn't raw counts. Export from the QC `.rds` (Step 2a), not a normalised object. |
| `only N genes shared with the reference` (RCTD) | The Xenium object's genes aren't gene symbols; ask. |
| `there is no package called 'spacexr'` | In R: `remotes::install_github("dmcable/spacexr", build_vignettes = FALSE)` |
| `only cells.parquet was found, which needs the arrow package` | In R: `install.packages("arrow")`. |
| cell2location takes many hours | `torch.cuda.is_available()` is False, so it runs on the CPU (8+ hours per section). That's expected; see Step 2c. |
| Very many `Not scored` cells | The sample is very sparse. Check `median_transcripts_per_cell` in `rctd_summary.csv`. Lowering `UMI_min` scores more cells but with less confidence. |
| RCTD stops with an error about cell types having too few cells | A reference type has fewer than `CELL_MIN_INSTANCE` cells. This doesn't happen with the shared reference. |
| Anything else | Send the last lines of the output (or `log.txt` / `rctd_log.txt`) and the command you ran. |

QC settings are explained in [`../1_qc_explorer/README.md`](../1_qc_explorer/README.md).

---

## The reference (maintainer only)

Built from `2_scRNA_merging/_merged_scRNA/scRNA_merged_harmony.h5ad`: 321,394 cells from 71 samples and 6 datasets, with raw counts. Run in the `cell2loc` environment, from `3_spatial_annotation/reference/`:

```bash
python build_reference.py          # ~42 min on a laptop GPU (RTX 3050 Ti); writes the shared files and the cell2location signatures
Rscript build_rctd_reference.R     # a few minutes; writes bladder_reference_v1_rctd.rds
```

The outputs go to `2_scRNA_merging/_merged_scRNA/spatial_reference_v1/`, which git ignores. Copy the four files listed under [Check you have everything](#check-you-have-everything) to the shared drive.

How it's made, and why:

- **Labels:** `cell_type` (10 broad types; `Unresolved` left out).
- **Cells:** at most 10,000 per type, chosen at random, so each type keeps its mix of datasets and patients. Both methods use the same cells (`reference_cells.csv`).
- **Genes some datasets didn't measure.** The merged object stores them as 0 for that dataset's cells.
  - Where the same cell type expresses the gene in the other datasets (≥5% of cells), those zeros are wrong, so the gene is dropped from both references (1,393 genes; `excluded_genes_unmeasured.csv`).
  - The main cases are GSE149652 (sorted T cells), which has no TCR genes, and genes missing from GSE130001's gene list. The rest are mostly lncRNAs and genes stored under an older name in one dataset.
  - Panel genes affected: 9 on DUTRENEO's panel (e.g. TRAC, PECAM1, CXCL9, FBLN1), 10 on GSE345644's and 87 on the 5K panel.
- **Mitochondrial genes** are dropped.
- **cell2location model:**
  - Batch is the sample (`dataset:sample`), and the dataset is a technical covariate, so each dataset's gene-level detection differences are modelled rather than mistaken for cell-type differences.
  - It trains for 250 epochs. `reference_training_progress.png` shows whether that was enough.
- **Gene names:** signatures and the RCTD reference use gene symbols. `reference_genes.csv` lists other names (older symbols, Ensembl IDs), so genes named differently in a spatial dataset still match.

`reference_summary.csv` (and `rctd_reference_summary.csv`) record every setting, the number of cells and genes at each step, training results, and the MD5 checksum of the outputs. Each team member's `summary.csv` also records the MD5 of the reference they used, so mismatched references show up.
