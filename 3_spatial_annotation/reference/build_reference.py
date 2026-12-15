#!/usr/bin/env python3

"""
Build the frozen bladder scRNA-seq reference (v1) for spatial annotation.

Run ONCE, by whoever maintains the reference (team members only need its
output files). In the cell2loc conda environment, from this folder:

    python build_reference.py
    Rscript build_rctd_reference.R

Source: the merged, Harmony-integrated scRNA-seq object
    2_scRNA_merging/_merged_scRNA/scRNA_merged_harmony.h5ad   (raw counts in X)

Steps
  1. Cells: every cell type in LABEL_KEY except EXCLUDE_LABELS, at most
     MAX_CELLS_PER_TYPE per type (random, so each type keeps its mix of
     datasets and samples). Both methods use the same cells.
  2. Genes a dataset didn't measure: the merged object holds them as 0 for
     that dataset's cells. Where the same cell type expresses the gene in the
     other datasets (detected in >= MISSING_GENE_MAX_DETECTION of its cells),
     those zeros are wrong, so the gene is dropped from both references.
     E.g. GSE149652 (sorted T cells) has no TCR genes (TRAC, TRBC1/2).
     Mitochondrial genes are dropped too.
  3. RCTD (Xenium) input: raw counts of the reference cells, gene symbols,
     written for build_rctd_reference.R.
  4. cell2location (Visium): cell2location's gene filter, then its reference
     regression model (batch = sample, technical covariate = dataset), and
     the per-cell-type expression signatures.

Outputs, in OUT_DIR (default 2_scRNA_merging/_merged_scRNA/spatial_reference_v1/)
  shared
    reference_cells.csv                cells used: label, dataset, sample
    reference_cells_per_type.csv       cells per cell type and dataset
    reference_genes.csv                symbol, Ensembl ID, other names, which
                                       reference(s) use the gene
    excluded_genes_unmeasured.csv      genes dropped in step 2 and why
    reference_summary.csv              EVERY parameter used + results
  for RCTD (Xenium)
    rctd_reference_counts.h5           build_rctd_reference.R turns this into
                                       bladder_reference_v1_rctd.rds
  for cell2location (Visium)
    bladder_reference_v1_signatures.csv   genes (symbols) x cell types
    cell2location_model/
    reference_training_history.csv / _blocks.csv / _progress.png
    reference_model_qc.png, reference_gene_filter.png
"""

from pathlib import Path
import argparse
import datetime as dt
import hashlib
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "visium_cell2location"))

from run_cell2location import (  # noqa: E402  (same plot as the team's runs)
    plot_training_progress,
    training_outcome,
)


# =============================================================================
# SETTINGS
# =============================================================================

MERGED_DIR = REPO / "2_scRNA_merging" / "_merged_scRNA"
H5AD = MERGED_DIR / "scRNA_merged_harmony.h5ad"
GENE_MAPPING = MERGED_DIR / "gene_mapping.csv"
OUT_DIR = MERGED_DIR / "spatial_reference_v1"

REFERENCE_VERSION = "bladder_reference_v1"

# Cells
LABEL_KEY = "cell_type"
EXCLUDE_LABELS = ["Unresolved"]
MAX_CELLS_PER_TYPE = 10000

# Genes a dataset didn't measure (step 2)
MISSING_GENE_MAX_DETECTION = 0.05   # drop if detected in >= 5% of the type elsewhere
MIN_CELLS_FOR_CHECK = 50            # only check cell types with this many cells

# RCTD input: genes detected in at least this many reference cells
RCTD_MIN_CELLS_PER_GENE = 10

# cell2location gene filter (values from the cell2location tutorial)
FILTER_CELL_COUNT_CUTOFF = 5
FILTER_CELL_PERCENTAGE_CUTOFF2 = 0.03
FILTER_NONZ_MEAN_CUTOFF = 1.12

# cell2location reference regression model
BATCH_KEY = "batch"                      # = dataset:sample, made below
CATEGORICAL_COVARIATE_KEYS = ["dataset"] # gene-specific technical effect per dataset
MAX_EPOCHS = 250
BATCH_SIZE = 2500
LEARNING_RATE = 0.002
POSTERIOR_SAMPLES = 1000
PROGRESS_BLOCK_EPOCHS = 25
ACCELERATOR = "auto"

SEED = 42

# =============================================================================


def say(message):
    print(f"[{dt.datetime.now():%H:%M:%S}] {message}", flush=True)


def file_md5(path, chunk=2**20):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)
    return digest.hexdigest()


def read_elem(group):
    try:
        from anndata.io import read_elem as reader
    except ImportError:
        from anndata.experimental import read_elem as reader
    return reader(group)


# -----------------------------------------------------------------------------
# 1. Cells
# -----------------------------------------------------------------------------

def select_cells(obs, max_per_type, rng):
    labels = obs[LABEL_KEY].astype(str)
    keep = []

    for label, idx in labels.groupby(labels).groups.items():
        if label in EXCLUDE_LABELS:
            continue

        positions = obs.index.get_indexer(idx)

        if len(positions) > max_per_type:
            positions = rng.choice(positions, max_per_type, replace=False)

        keep.append(np.sort(positions))

    return np.sort(np.concatenate(keep))


def read_rows(h5, rows, n_genes, chunk=40000):
    """Read the selected cells' raw counts (CSR rows) without loading all cells."""

    indptr = h5["X/indptr"][:]
    data_parts, index_parts, lengths = [], [], []

    for start in range(0, len(indptr) - 1, chunk):
        end = min(start + chunk, len(indptr) - 1)
        wanted = rows[(rows >= start) & (rows < end)]

        if not len(wanted):
            continue

        a, b = indptr[start], indptr[end]
        data = h5["X/data"][a:b]
        index = h5["X/indices"][a:b]

        for r in wanted:
            s, e = indptr[r] - a, indptr[r + 1] - a
            data_parts.append(data[s:e])
            index_parts.append(index[s:e])
            lengths.append(e - s)

    new_indptr = np.concatenate([[0], np.cumsum(lengths)])

    return sp.csr_matrix(
        (
            np.concatenate(data_parts).astype(np.float32),
            np.concatenate(index_parts),
            new_indptr,
        ),
        shape=(len(rows), n_genes),
    )


# -----------------------------------------------------------------------------
# 2. Genes a dataset didn't measure
# -----------------------------------------------------------------------------

def unmeasured_expressed_genes(X, obs, var):
    """Genes held as 0 for a dataset that didn't measure them, though the same
    cell type expresses them in the other datasets."""

    measured_in = var["datasets"].astype(str).str.split(";")
    labels = obs[LABEL_KEY].astype(str).to_numpy()
    datasets = obs["dataset"].astype(str).to_numpy()
    rows = []

    for dataset in sorted(set(datasets)):
        missing = np.where([dataset not in m for m in measured_in])[0]

        if not len(missing):
            continue

        for label in sorted(set(labels[datasets == dataset])):
            here = (labels == label) & (datasets == dataset)
            elsewhere = (labels == label) & (datasets != dataset)

            if here.sum() < MIN_CELLS_FOR_CHECK or elsewhere.sum() < MIN_CELLS_FOR_CHECK:
                continue

            detected = np.asarray(
                (X[elsewhere][:, missing] > 0).mean(axis=0)
            ).ravel()

            for j in np.where(detected >= MISSING_GENE_MAX_DETECTION)[0]:
                g = missing[j]
                rows.append({
                    "gene_id": var.index[g],
                    "symbol": var["gene_symbol"].iloc[g],
                    "not_measured_in": dataset,
                    "cell_type": label,
                    "cells_of_type_in_that_dataset": int(here.sum()),
                    "detected_in_type_elsewhere": round(float(detected[j]), 3),
                })

    return pd.DataFrame(
        rows,
        columns=[
            "gene_id", "symbol", "not_measured_in", "cell_type",
            "cells_of_type_in_that_dataset", "detected_in_type_elsewhere",
        ],
    )


# -----------------------------------------------------------------------------
# Gene symbols
# -----------------------------------------------------------------------------

def to_symbols(gene_ids, var, totals):
    """Ensembl IDs -> symbols; where two IDs share a symbol keep the one with
    more counts. Returns (kept positions, their symbols)."""

    symbols = var.loc[gene_ids, "gene_symbol"].astype(str).to_numpy()
    order = np.argsort(-np.asarray(totals))
    seen, keep = set(), []

    for i in order:
        if symbols[i] not in seen:
            seen.add(symbols[i])
            keep.append(i)

    keep = np.sort(np.array(keep))
    return keep, symbols[keep]


def write_counts_h5(X_cells_by_genes, barcodes, genes, path):
    """10x .h5 layout (genes x cells, CSC) == the CSR rows of cells x genes."""

    import h5py

    X = sp.csr_matrix(X_cells_by_genes)
    X.sort_indices()

    if path.exists():
        path.unlink()

    with h5py.File(path, "w") as h5:
        m = h5.create_group("matrix")
        m.create_dataset("data", data=np.rint(X.data).astype(np.int32), compression="gzip", compression_opts=4)
        m.create_dataset("indices", data=X.indices.astype(np.int32), compression="gzip", compression_opts=4)
        m.create_dataset("indptr", data=X.indptr.astype(np.int64))
        m.create_dataset("shape", data=np.array([X.shape[1], X.shape[0]], dtype=np.int64))
        m.create_dataset("barcodes", data=np.array(barcodes, dtype="S"))
        f = m.create_group("features")
        f.create_dataset("name", data=np.array(genes, dtype="S"))
        f.create_dataset("id", data=np.array(genes, dtype="S"))
        f.create_dataset("feature_type", data=np.array(["Gene Expression"] * len(genes), dtype="S"))
        f.create_dataset("genome", data=np.array([""] * len(genes), dtype="S"))


def other_names_table(mapping_file):
    gm = pd.read_csv(mapping_file)
    other = {}

    for gid, symbol, orig in zip(gm["gene_id"], gm["symbol"], gm["original_names"].fillna("")):
        names = [n.strip() for n in str(orig).split(";")]
        other[gid] = "; ".join(n for n in names if n and n != symbol)

    return other


# -----------------------------------------------------------------------------
# main
# -----------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--out", type=Path, default=OUT_DIR)
    parser.add_argument("--max-cells-per-type", type=int, default=MAX_CELLS_PER_TYPE)
    parser.add_argument("--epochs", type=int, default=MAX_EPOCHS)
    parser.add_argument("--posterior-samples", type=int, default=POSTERIOR_SAMPLES)
    parser.add_argument("--progress-block", type=int, default=PROGRESS_BLOCK_EPOCHS)
    parser.add_argument("--skip-cell2location", action="store_true",
                        help="only write the shared files and the RCTD input")
    args = parser.parse_args()

    import anndata as ad
    import h5py

    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    clock = time.time()
    started = dt.datetime.now()
    rng = np.random.default_rng(SEED)
    summary = {
        "reference_version": REFERENCE_VERSION,
        "source_h5ad": str(H5AD),
        "label_key": LABEL_KEY,
        "excluded_labels": "; ".join(EXCLUDE_LABELS),
        "max_cells_per_type": args.max_cells_per_type,
        "seed": SEED,
    }

    # ---- 1. cells ---------------------------------------------------------------
    say(f"Reading cell and gene tables from {H5AD.name}")
    with h5py.File(H5AD, "r") as h5:
        obs = read_elem(h5["obs"])
        var = read_elem(h5["var"])

        rows = select_cells(obs, args.max_cells_per_type, rng)
        say(f"Selected {len(rows):,} of {len(obs):,} cells; reading their counts")
        X = read_rows(h5, rows, var.shape[0])

    obs = obs.iloc[rows].copy()
    for col in obs.columns:
        if isinstance(obs[col].dtype, pd.CategoricalDtype):
            obs[col] = obs[col].cat.remove_unused_categories()

    if obs.groupby("sample", observed=True)["dataset"].nunique().max() > 1:
        say("Sample names repeat across datasets; batches use dataset:sample")
    obs[BATCH_KEY] = (obs["dataset"].astype(str) + ":" + obs["sample"].astype(str)).astype("category")

    counts_table = pd.crosstab(obs[LABEL_KEY].astype(str), obs["dataset"].astype(str), margins=True, margins_name="total")
    counts_table.to_csv(out / "reference_cells_per_type.csv")
    obs[[LABEL_KEY, "dataset", "sample", "patient_uid", "nCount_RNA"]].rename_axis("cell").to_csv(out / "reference_cells.csv")

    per_type = obs[LABEL_KEY].astype(str).value_counts()
    say("Cells per type: " + ", ".join(f"{k} {v:,}" for k, v in per_type.items()))
    summary.update({
        "cells_used": len(obs),
        "cell_types": len(per_type),
        "cells_per_type": "; ".join(f"{k}={v}" for k, v in per_type.items()),
        "datasets": "; ".join(sorted(obs["dataset"].astype(str).unique())),
        "batches": obs[BATCH_KEY].nunique(),
    })

    # ---- 2. genes --------------------------------------------------------------
    symbols = var["gene_symbol"].astype(str)
    is_mito = symbols.str.upper().str.startswith("MT-").to_numpy()

    say("Checking genes that some datasets didn't measure")
    excluded = unmeasured_expressed_genes(X, obs, var)
    excluded.to_csv(out / "excluded_genes_unmeasured.csv", index=False)
    drop_ids = set(excluded["gene_id"])
    say(f"Dropping {len(drop_ids)} genes held as 0 where they shouldn't be"
        + (": " + ", ".join(sorted(excluded['symbol'].unique())[:25]) if len(drop_ids) else ""))

    usable = ~is_mito & ~var.index.isin(list(drop_ids))
    summary.update({
        "missing_gene_max_detection": MISSING_GENE_MAX_DETECTION,
        "missing_gene_min_cells_for_check": MIN_CELLS_FOR_CHECK,
        "genes_in_source": var.shape[0],
        "genes_mitochondrial_dropped": int(is_mito.sum()),
        "genes_unmeasured_dropped": len(drop_ids),
    })

    other_names = other_names_table(GENE_MAPPING)
    cells_per_gene = np.asarray((X > 0).sum(axis=0)).ravel()
    totals = np.asarray(X.sum(axis=0)).ravel()

    # ---- 3. RCTD input -----------------------------------------------------------
    rctd_cols = np.where(usable & (cells_per_gene >= RCTD_MIN_CELLS_PER_GENE))[0]
    keep, rctd_symbols = to_symbols(var.index[rctd_cols], var, totals[rctd_cols])
    rctd_cols = rctd_cols[keep]

    say(f"Writing RCTD input: {len(obs):,} cells x {len(rctd_cols):,} genes")
    write_counts_h5(X[:, rctd_cols], obs.index.astype(str), rctd_symbols, out / "rctd_reference_counts.h5")
    summary.update({
        "rctd_min_cells_per_gene": RCTD_MIN_CELLS_PER_GENE,
        "rctd_reference_genes": len(rctd_cols),
    })
    rctd_ids = set(var.index[rctd_cols])

    # ---- 4. cell2location ---------------------------------------------------------
    signature_ids = set()

    if not args.skip_cell2location:
        import cell2location
        import scvi
        from cell2location.models import RegressionModel
        from cell2location.utils.filtering import filter_genes

        scvi.settings.seed = SEED

        adata = ad.AnnData(X=X[:, np.where(usable)[0]], obs=obs, var=var.loc[usable].copy())
        for col in [LABEL_KEY, BATCH_KEY] + CATEGORICAL_COVARIATE_KEYS:
            adata.obs[col] = adata.obs[col].astype(str).astype("category")

        say("cell2location gene filter")
        selected = filter_genes(
            adata,
            cell_count_cutoff=FILTER_CELL_COUNT_CUTOFF,
            cell_percentage_cutoff2=FILTER_CELL_PERCENTAGE_CUTOFF2,
            nonz_mean_cutoff=FILTER_NONZ_MEAN_CUTOFF,
        )
        plt.savefig(out / "reference_gene_filter.png", dpi=150, bbox_inches="tight")
        plt.close("all")
        adata = adata[:, selected].copy()
        say(f"{adata.n_vars:,} genes kept for cell2location")

        RegressionModel.setup_anndata(
            adata=adata,
            batch_key=BATCH_KEY,
            labels_key=LABEL_KEY,
            categorical_covariate_keys=CATEGORICAL_COVARIATE_KEYS,
        )
        model = RegressionModel(adata)

        say(f"Training the reference model ({args.epochs} epochs)")
        train_clock = time.time()
        model.train(
            max_epochs=args.epochs,
            batch_size=BATCH_SIZE,
            train_size=1,
            lr=LEARNING_RATE,
            accelerator=ACCELERATOR,
        )
        train_minutes = (time.time() - train_clock) / 60
        say(f"Training done in {train_minutes:.1f} min")

        losses = model.history["elbo_train"].iloc[:, 0].to_numpy(dtype=float)
        pd.DataFrame({"epoch": np.arange(1, len(losses) + 1), "elbo_loss": losses}).to_csv(
            out / "reference_training_history.csv", index=False)
        blocks = plot_training_progress(
            losses, args.progress_block, out / "reference_training_progress.png",
            f"{REFERENCE_VERSION}: cell2location reference model training")
        blocks.to_csv(out / "reference_training_blocks.csv", index=False)

        say("Exporting the posterior")
        adata = model.export_posterior(
            adata,
            sample_kwargs={"num_samples": args.posterior_samples, "batch_size": BATCH_SIZE, "accelerator": ACCELERATOR},
        )
        model.save(str(out / "cell2location_model"), overwrite=True)

        try:
            model.plot_QC()
            plt.savefig(out / "reference_model_qc.png", dpi=150, bbox_inches="tight")
        except Exception as error:  # a QC plot is not worth failing the build
            say(f"QC plot skipped: {error}")
        plt.close("all")

        factors = list(adata.uns["mod"]["factor_names"])
        cols = [f"means_per_cluster_mu_fg_{f}" for f in factors]
        source = adata.varm["means_per_cluster_mu_fg"] if "means_per_cluster_mu_fg" in adata.varm else adata.var
        signatures = pd.DataFrame(np.asarray(source[cols], dtype=float), index=adata.var_names, columns=factors)

        keep, sig_symbols = to_symbols(signatures.index, var, signatures.sum(axis=1).to_numpy())
        signature_ids = set(signatures.index[keep])
        signatures = signatures.iloc[keep]
        signatures.index = pd.Index(sig_symbols, name="gene")
        sig_file = out / f"{REFERENCE_VERSION}_signatures.csv"
        signatures.to_csv(sig_file)
        say(f"Signatures: {signatures.shape[0]:,} genes x {signatures.shape[1]} cell types -> {sig_file.name}")

        summary.update({
            "c2l_filter_cell_count_cutoff": FILTER_CELL_COUNT_CUTOFF,
            "c2l_filter_cell_percentage_cutoff2": FILTER_CELL_PERCENTAGE_CUTOFF2,
            "c2l_filter_nonz_mean_cutoff": FILTER_NONZ_MEAN_CUTOFF,
            "c2l_batch_key": "dataset:sample",
            "c2l_categorical_covariates": "; ".join(CATEGORICAL_COVARIATE_KEYS),
            "c2l_max_epochs": args.epochs,
            "c2l_batch_size": BATCH_SIZE,
            "c2l_learning_rate": LEARNING_RATE,
            "c2l_posterior_samples": args.posterior_samples,
            "c2l_accelerator": ACCELERATOR,
            "c2l_training_minutes": round(train_minutes, 1),
            **{f"c2l_{k}": v for k, v in training_outcome(losses, blocks).items()},
            "c2l_progress_block_epochs": args.progress_block,
            "c2l_signature_genes": signatures.shape[0],
            "c2l_signatures_md5": file_md5(sig_file),
            "cell2location_version": cell2location.__version__,
            "scvi_tools_version": scvi.__version__,
        })

    # ---- gene table (both references) --------------------------------------------
    ids = sorted(rctd_ids | signature_ids)
    genes = pd.DataFrame({
        "symbol": var.loc[ids, "gene_symbol"].astype(str).to_numpy(),
        "gene_id": ids,
        "other_names": [other_names.get(i, "") for i in ids],
        "in_cell2location_signatures": [i in signature_ids for i in ids],
        "in_rctd_reference": [i in rctd_ids for i in ids],
    }).sort_values("symbol")
    genes.to_csv(out / "reference_genes.csv", index=False)

    import anndata
    summary.update({
        "started": started.isoformat(timespec="seconds"),
        "finished": dt.datetime.now().isoformat(timespec="seconds"),
        "runtime_minutes": round((time.time() - clock) / 60, 1),
        "anndata_version": anndata.__version__,
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
    })
    pd.DataFrame([summary]).to_csv(out / "reference_summary.csv", index=False)
    say(f"Done. Outputs in {out}")


if __name__ == "__main__":
    main()
