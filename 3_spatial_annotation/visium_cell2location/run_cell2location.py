#!/usr/bin/env python3

"""
Bladder Cancer Spatial Atlas
cell2location deconvolution for Visium (adapted from the lab's PDAC template)

USAGE
-----
    conda activate cell2loc
    python run_cell2location.py path/to/cell2location_config.csv path/to/bladder_reference_v1_signatures.csv

(or set CONFIG_PATH and REFERENCE_SIGNATURES below and run without arguments)

INPUT
-----
A config CSV with one row per Visium section. export_visium_for_cell2location.R
writes it into your results folder (<results>/cell2location_config.csv) from a
visium_qc.R output folder. Columns:

    sample_id             section name
    input                 the section's cell2location_input/ folder (written by
                          export_visium_for_cell2location.R), or an .h5ad with
                          raw counts in adata.layers["counts"]
    platform              e.g. Visium, Visium FFPE, Visium CytAssist
    n_cells_per_location  expected cells per spot (estimate from the H&E)
    detection_alpha       20 (default) or 200 for low technical variation
    max_epochs            30000 (default)
    dataset, patient, notes   optional, copied into the outputs

Relative paths in the config are relative to the config file's folder.

REFERENCE
---------
Frozen bladder reference v1 (build_reference.py in ../reference/):
    bladder_reference_v1_signatures.csv    genes x cell types
    reference_genes.csv                    gene symbols + other names, used
                                           to match genes named differently

OUTPUTS
-------
<OUTPUT_ROOT> is the cell2location/ folder next to the config, i.e.
<results>/cell2location/ (or OUTPUT_ROOT below, if set). Nothing is written
into the QC output folder.

<OUTPUT_ROOT>/summary.csv                 one row per section: EVERY parameter
                                          used, gene counts, training result,
                                          runtime and software versions
<OUTPUT_ROOT>/failures.csv                sections that failed (if any)
<OUTPUT_ROOT>/run_info.json
<OUTPUT_ROOT>/<sample_id>/
    <sample_id>_cell2location.h5ad
    <sample_id>_abundance_mean.csv        estimated cells of each type per spot
    <sample_id>_abundance_q05.csv         lower bound (5% quantile)
    <sample_id>_abundance_q95.csv         upper bound (95% quantile)
    <sample_id>_proportions.csv           abundance_mean scaled to sum to 1 per spot
    <sample_id>_summary.csv               this section's row of summary.csv
    <sample_id>_mapping_genes.txt
    <sample_id>_training_history.csv      loss at every epoch
    <sample_id>_training_blocks.csv       mean loss and % improvement per block
    <sample_id>_training_progress.png     how much the model improved per block
    model/
    figures/

IMPORTANT
---------
Do NOT substitute normalized/log-transformed data for raw counts.
Do NOT use preprocessing HVGs as the cell2location gene set: the mapping genes
are the genes shared by the section and the frozen reference signatures.
"""

from pathlib import Path
import datetime as dt
import hashlib
import json
import platform as py_platform
import sys
import time
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np
import pandas as pd
import scipy.sparse as sp


# =============================================================================
# DATASET-SPECIFIC CONFIGURATION — LAB MEMBERS EDIT THIS SECTION ONLY
# =============================================================================

# One row per Visium section (export_visium_for_cell2location.R writes it).
# A path given on the command line takes precedence.
CONFIG_PATH = Path("cell2location_config.csv")

# Where the shared frozen reference is stored on the computer/HPC running cell2location.
# Giving the path as the 2nd command-line argument overrides this (no need to edit the script).
REFERENCE_SIGNATURES = Path(
    "/PATH/TO/spatial_reference_v1/bladder_reference_v1_signatures.csv"
)

# Gene table that ships with the signatures (same folder by default).
REFERENCE_GENES = None

REFERENCE_VERSION = "bladder_reference_v1"

# None = "<folder of the config file>/cell2location"
OUTPUT_ROOT = None

# Raw counts in an .h5ad input (export folders always hold raw counts).
COUNTS_LAYER = "counts"

# Minimum number of shared non-mitochondrial genes required.
# Do not change without documenting why.
MIN_SHARED_GENES = 3000

# Training. Adam learning rate used by cell2location's tutorial.
LEARNING_RATE = 0.002

# Training-progress plot: one bar per this many epochs.
PROGRESS_BLOCK_EPOCHS = 1000

# Posterior sampling settings.
POSTERIOR_SAMPLES = 1000
POSTERIOR_BATCH_SIZE = 2500

SEED = 42

# "auto" will use an available GPU. Use "cpu" if your system has none.
ACCELERATOR = "auto"
DEVICE = "auto"

# Prevent accidental overwriting of finished samples.
OVERWRITE = False

# =============================================================================
# END DATASET-SPECIFIC CONFIGURATION
# =============================================================================


REQUIRED_CONFIG_COLUMNS = {
    "sample_id",
    "platform",
    "n_cells_per_location",
    "detection_alpha",
    "max_epochs",
}

# The PDAC template called the input column "processed_h5ad"; both work.
INPUT_COLUMNS = ("input", "processed_h5ad")

# A block that improves the loss by less than this is treated as flat.
CONVERGED_IMPROVEMENT_PCT = 0.1

# Chart colors (validated default palette; text never uses series colors).
COLOR_EPOCH = "#9dc8f7"
COLOR_BLOCK = "#1b64be"
COLOR_BAR = "#257de0"
COLOR_TEXT = "#191919"
COLOR_TEXT_2 = "#666666"
COLOR_GRID = "#e6e6e6"


# =============================================================================
# Reference
# =============================================================================

def file_md5(path, chunk=2**20):
    """MD5 of a file, so a summary row says exactly which reference was used."""

    digest = hashlib.md5()

    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(chunk), b""):
            digest.update(block)

    return digest.hexdigest()


def load_signatures(path):
    """Load and validate the frozen bladder reference signatures."""

    if not path.exists():
        raise FileNotFoundError(
            f"Reference signature file not found: {path}"
        )

    sig = pd.read_csv(path, index_col=0)

    # Remove cell2location's internal prefix if the file still has it.
    prefix = "means_per_cluster_mu_fg_"

    sig.columns = [
        c[len(prefix):] if c.startswith(prefix) else c
        for c in sig.columns
    ]

    if sig.index.has_duplicates:
        duplicates = (
            sig.index[sig.index.duplicated()]
            .unique()
            .tolist()[:10]
        )

        raise ValueError(
            "Reference signature gene index contains duplicates. "
            f"Examples: {duplicates}"
        )

    values = sig.to_numpy(dtype=float)

    if not np.isfinite(values).all():
        raise ValueError(
            "Reference signatures contain non-finite values."
        )

    if (values < 0).any():
        raise ValueError(
            "Reference signatures contain negative values."
        )

    print(
        f"Loaded {REFERENCE_VERSION}: "
        f"{sig.shape[0]} genes x {sig.shape[1]} cell types"
    )

    print(
        "Reference cell types:",
        ", ".join(sig.columns)
    )

    return sig


def load_gene_aliases(path, signature_genes):
    """
    Map other names of a gene (older symbols, Ensembl IDs) to the symbol used
    in the signatures, so genes named differently in a section still match.
    """

    if path is None or not Path(path).exists():
        print(
            "No reference gene table found; matching genes by symbol only."
        )
        return {}

    table = pd.read_csv(path)
    signature_genes = set(signature_genes)
    aliases = {}

    for symbol, gene_id, others in zip(
        table["symbol"],
        table["gene_id"],
        table["other_names"].fillna(""),
    ):
        if symbol not in signature_genes:
            continue

        names = [str(gene_id)] + [
            name.strip()
            for name in str(others).split(";")
        ]

        for name in names:
            if name and name not in signature_genes:
                aliases.setdefault(name, symbol)

    return aliases


def load_config(path):
    """Load and validate the sample-level deconvolution configuration."""

    if not path.exists():
        raise FileNotFoundError(
            f"Deconvolution config not found: {path}"
        )

    cfg = pd.read_csv(path)

    missing = REQUIRED_CONFIG_COLUMNS.difference(cfg.columns)

    if missing:
        raise ValueError(
            "Config file is missing required columns: "
            + ", ".join(sorted(missing))
        )

    input_column = next(
        (c for c in INPUT_COLUMNS if c in cfg.columns),
        None,
    )

    if input_column is None:
        raise ValueError(
            "Config file needs an 'input' column "
            "(or 'processed_h5ad', as in the PDAC template)."
        )

    cfg = cfg.rename(columns={input_column: "input"})

    if cfg.empty:
        raise ValueError(
            "Deconvolution config contains no samples."
        )

    if cfg["sample_id"].duplicated().any():
        duplicates = cfg.loc[
            cfg["sample_id"].duplicated(),
            "sample_id"
        ].tolist()

        raise ValueError(
            f"Duplicate sample_id values in config: {duplicates}"
        )

    return cfg


# =============================================================================
# Section input
# =============================================================================

def read_export_folder(folder):
    """
    Read a folder written by export_visium_for_cell2location.R:
    counts.h5 (10x layout, genes x spots, raw counts) + spots.csv (metadata).
    """

    import anndata as ad
    import h5py

    counts_file = folder / "counts.h5"
    spots_file = folder / "spots.csv"

    for f in (counts_file, spots_file):
        if not f.exists():
            raise FileNotFoundError(
                f"{f.name} not found in {folder}. "
                "Run export_visium_for_cell2location.R first."
            )

    def strings(dataset):
        return [
            x.decode() if isinstance(x, bytes) else str(x)
            for x in dataset[:]
        ]

    with h5py.File(counts_file, "r") as h5:
        m = h5["matrix"]
        shape = tuple(int(x) for x in m["shape"][:])

        counts = sp.csc_matrix(
            (m["data"][:], m["indices"][:], m["indptr"][:]),
            shape=shape,
        )

        barcodes = strings(m["barcodes"])
        genes = strings(m["features"]["name"])

    spots = pd.read_csv(
        spots_file,
        index_col=0,
        keep_default_na=False,
        na_values=[""],
    )

    spots.index = spots.index.astype(str)

    missing = set(barcodes) - set(spots.index)

    if missing:
        raise ValueError(
            f"{len(missing)} spots in counts.h5 have no row in spots.csv."
        )

    spots = spots.loc[barcodes]

    adata = ad.AnnData(
        X=counts.T.tocsr().astype(np.float32),
        obs=spots,
        var=pd.DataFrame(index=pd.Index(genes, name="gene")),
    )

    adata.layers[COUNTS_LAYER] = adata.X.copy()

    if {"pxl_col", "pxl_row"}.issubset(spots.columns):
        # Scanpy convention: column 0 = image x, column 1 = image y.
        adata.obsm["spatial"] = spots[
            ["pxl_col", "pxl_row"]
        ].to_numpy(dtype=float)

    return adata


def read_section(input_path):
    """Read one section from an export folder or an .h5ad."""

    import scanpy as sc

    if input_path.is_dir():
        return read_export_folder(input_path)

    if input_path.suffix.lower() == ".h5ad":
        return sc.read_h5ad(input_path)

    raise ValueError(
        f"Input must be an export folder or an .h5ad file: {input_path}"
    )


def matrix_values(x):
    """Return stored matrix values without unnecessarily densifying sparse data."""

    if sp.issparse(x):
        return x.data

    return np.asarray(x).ravel()


def check_raw_counts(adata, sample_id):
    """
    Confirm that the preserved counts layer is compatible with raw UMI counts.
    """

    if COUNTS_LAYER not in adata.layers:
        raise ValueError(
            f"{sample_id}: missing "
            f"adata.layers['{COUNTS_LAYER}']. "
            "Stop and return to preprocessing. "
            "Do not use normalized/log-transformed data for cell2location."
        )

    values = matrix_values(
        adata.layers[COUNTS_LAYER]
    )

    if values.size == 0:
        raise ValueError(
            f"{sample_id}: counts layer is empty."
        )

    if not np.isfinite(values).all():
        raise ValueError(
            f"{sample_id}: counts layer contains non-finite values."
        )

    if (values < 0).any():
        raise ValueError(
            f"{sample_id}: counts layer contains negative values."
        )

    nonzero = values[values != 0]

    if nonzero.size:
        fractional_fraction = np.mean(
            np.abs(
                nonzero - np.rint(nonzero)
            ) > 1e-6
        )
    else:
        fractional_fraction = 0.0

    print(
        f"{sample_id}: fractional non-zero counts = "
        f"{fractional_fraction:.6%}"
    )

    # Raw UMI counts should be integer-like.
    if fractional_fraction > 0.001:
        raise ValueError(
            f"{sample_id}: more than 0.1% of non-zero values "
            "in the counts layer are fractional. "
            "The object may not contain raw counts. "
            "Stop and review the dataset before deconvolution."
        )

    return float(fractional_fraction)


def match_genes(adata, signatures, aliases, sample_id):
    """
    Name the section's genes as the reference does.

    A gene matches the reference by symbol, or else by one of its other names
    (older symbol or Ensembl ID) from the reference gene table. If an .h5ad
    keeps symbols in var["gene_symbol"], those are tried too.

    Returns {section gene name: reference symbol} and match counts.
    """

    reference = set(signatures.index)
    names = pd.Index(adata.var_names.astype(str))

    symbol_col = None

    if "gene_symbol" in adata.var.columns:
        symbol_col = adata.var["gene_symbol"].astype(str).to_numpy()

    mapping = {}
    how = {}

    for i, name in enumerate(names):
        candidates = [name]

        if symbol_col is not None:
            candidates.append(symbol_col[i])

        target, kind = None, None

        for cand in candidates:
            if cand in reference:
                target, kind = cand, "symbol"
                break

        if target is None:
            for cand in candidates:
                if cand in aliases:
                    target, kind = aliases[cand], "other name"
                    break

        if target is not None:
            mapping[name] = target
            how[name] = kind

    # Two section genes naming the same reference gene: keep the exact match.
    by_target = {}

    for name, target in mapping.items():
        by_target.setdefault(target, []).append(name)

    dropped = []

    for target, names_for in by_target.items():
        if len(names_for) > 1:
            exact = [n for n in names_for if how[n] == "symbol"]
            keep = exact[0] if exact else names_for[0]

            for n in names_for:
                if n != keep:
                    dropped.append(n)
                    del mapping[n]

    stats = {
        "genes_matched_by_symbol": sum(
            1 for n in mapping if how[n] == "symbol"
        ),
        "genes_matched_by_other_name": sum(
            1 for n in mapping if how[n] == "other name"
        ),
        "genes_duplicate_dropped": len(dropped),
    }

    print(
        f"{sample_id}: {len(mapping)} section genes match the reference "
        f"({stats['genes_matched_by_symbol']} by symbol, "
        f"{stats['genes_matched_by_other_name']} by another name)"
    )

    return mapping, stats


def prepare_mapping_data(
    adata,
    signatures,
    aliases,
    sample_id,
):
    """
    Construct the cell2location spatial object.

    Only genes shared with the reference are used.
    Mitochondrial genes are excluded from mapping.
    """

    fractional = check_raw_counts(
        adata,
        sample_id,
    )

    mapping, gene_stats = match_genes(
        adata,
        signatures,
        aliases,
        sample_id,
    )

    adata = adata[:, list(mapping)].copy()
    adata.var_names = [mapping[g] for g in adata.var_names]

    if adata.var_names.has_duplicates:
        raise ValueError(
            f"{sample_id}: duplicate gene names are present. "
            "Do not silently make them unique. "
            "Resolve gene identifiers before proceeding."
        )

    # Keep reference ordering.
    present = set(adata.var_names)

    shared_genes = [
        gene
        for gene in signatures.index
        if (
            gene in present
            and not gene.upper().startswith("MT-")
        )
    ]

    print(
        f"{sample_id}: shared non-mitochondrial "
        f"mapping genes = {len(shared_genes)}"
    )

    if len(shared_genes) < MIN_SHARED_GENES:
        raise ValueError(
            f"{sample_id}: only {len(shared_genes)} shared "
            f"non-mitochondrial genes with {REFERENCE_VERSION}. "
            f"The minimum required by this script is "
            f"{MIN_SHARED_GENES}. "
            "Stop and review gene identifiers/platform."
        )

    if len(shared_genes) < 5000:
        warnings.warn(
            f"{sample_id}: only {len(shared_genes)} mapping genes "
            "are shared with the reference. "
            "Proceed only after reviewing whether this is expected "
            "for the dataset/platform."
        )

    adata_vis = (
        adata[:, shared_genes]
        .copy()
    )

    # IMPORTANT:
    # cell2location receives RAW counts in X.
    adata_vis.X = (
        adata_vis.layers[COUNTS_LAYER]
        .copy()
    )

    # Spots with no counts in the mapping genes break the model.
    totals = np.asarray(adata_vis.X.sum(axis=1)).ravel()
    empty = int((totals == 0).sum())

    if empty:
        print(
            f"{sample_id}: removing {empty} spots with no counts "
            "in the mapping genes"
        )
        adata_vis = adata_vis[totals > 0].copy()

    cell_state_df = (
        signatures.loc[shared_genes]
        .copy()
    )

    print(
        f"{sample_id}: cell2location input = "
        f"{adata_vis.n_obs} spots x "
        f"{adata_vis.n_vars} genes"
    )

    gene_stats["fractional_count_fraction"] = fractional
    gene_stats["spots_removed_no_mapping_counts"] = empty

    return (
        adata_vis,
        cell_state_df,
        shared_genes,
        gene_stats,
    )


# =============================================================================
# Outputs
# =============================================================================

def get_obsm_dataframe(
    adata,
    key,
    cell_types,
):
    """
    Extract a posterior abundance matrix with plain cell-type column names.

    cell2location stores columns as e.g. "meanscell_abundance_w_sf_T cells";
    the factor order is the reference's cell-type order.
    """

    if key not in adata.obsm:
        raise KeyError(
            f"Expected posterior abundance matrix "
            f"'{key}' was not created."
        )

    obj = adata.obsm[key]
    array = np.asarray(obj, dtype=float)

    if array.shape[1] != len(cell_types):
        raise ValueError(
            f"{key}: expected {len(cell_types)} "
            f"cell-type columns but found "
            f"{array.shape[1]}."
        )

    if isinstance(obj, pd.DataFrame):
        # Check the stored names end with the expected cell types, in order.
        for col, cell_type in zip(obj.columns, cell_types):
            if not str(col).endswith(str(cell_type)):
                raise ValueError(
                    f"{key}: column '{col}' does not match "
                    f"cell type '{cell_type}'."
                )

    return pd.DataFrame(
        array,
        index=adata.obs_names,
        columns=list(cell_types),
    )


def summarise_training(losses, block):
    """Mean loss per block of epochs and the % improvement on the block before."""

    losses = np.asarray(losses, dtype=float)
    rows = []

    for start in range(0, len(losses), block):
        segment = losses[start:start + block]

        rows.append({
            "block": len(rows) + 1,
            "epoch_start": start + 1,
            "epoch_end": start + len(segment),
            "mean_loss": float(segment.mean()),
            "last_loss": float(segment[-1]),
        })

    blocks = pd.DataFrame(rows)
    previous = blocks["mean_loss"].shift(1)

    blocks["improvement_pct"] = (
        (previous - blocks["mean_loss"]) / previous.abs() * 100
    )

    return blocks


def readable_number(value, _position=None):
    """26506102 -> '26.5M', 81234 -> '81.2k'."""

    value = float(value)

    for size, unit in ((1e9, "B"), (1e6, "M"), (1e3, "k")):
        if abs(value) >= size:
            return f"{value / size:.3g}{unit}"

    return f"{value:.3g}"


def percent(value):
    """Two significant digits: 12%, 0.94%, 0.012%."""

    return f"{value:.2g}%"


def epoch_label(epoch):
    """1000 -> '1k', 1500 -> '1.5k', 250 -> '250'."""

    if epoch >= 1000:
        text = f"{epoch / 1000:.1f}".rstrip("0").rstrip(".")
        return f"{text}k"

    return str(epoch)


def plot_training_progress(
    losses,
    block,
    output_png,
    title,
):
    """
    Two charts, one y-scale each:
      top    - the training loss (negative ELBO) at every epoch, with the mean
               of each block of epochs on top
      bottom - how much each block lowered the loss compared with the block
               before, in %. Bars under the dashed line mean training has
               levelled off.
    """

    losses = np.asarray(losses, dtype=float)
    epochs = np.arange(1, len(losses) + 1)
    blocks = summarise_training(losses, block)

    plt.rcParams.update({
        "font.size": 10,
        "axes.edgecolor": COLOR_TEXT_2,
        "axes.labelcolor": COLOR_TEXT,
        "xtick.color": COLOR_TEXT_2,
        "ytick.color": COLOR_TEXT_2,
    })

    fig, (ax_loss, ax_gain) = plt.subplots(
        2,
        1,
        figsize=(9, 7.5),
        gridspec_kw={"height_ratios": [3, 2], "hspace": 0.45},
    )

    # --- top: loss per epoch ------------------------------------------------
    ax_loss.plot(
        epochs,
        losses,
        color=COLOR_EPOCH,
        linewidth=1,
        label="Loss at each epoch",
    )

    mids = (blocks["epoch_start"] + blocks["epoch_end"]) / 2

    ax_loss.plot(
        mids,
        blocks["mean_loss"],
        color=COLOR_BLOCK,
        linewidth=2,
        marker="o",
        markersize=4,
        label=f"Mean of each {block:,} epochs",
    )

    # Log scale only when the loss falls by more than 10x (early epochs dominate).
    if (losses > 0).all() and losses.max() > 10 * losses.min():
        ax_loss.set_yscale("log")

    ax_loss.yaxis.set_major_formatter(
        matplotlib.ticker.FuncFormatter(readable_number)
    )
    ax_loss.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

    ax_loss.set_xlim(1, len(losses))
    ax_loss.set_xlabel("Epoch")
    ax_loss.set_ylabel("Training loss (negative ELBO)")
    ax_loss.set_title(
        "Training loss",
        loc="left",
        color=COLOR_TEXT,
        fontweight="bold",
    )
    ax_loss.legend(frameon=False, loc="upper right")
    ax_loss.annotate(
        f"final block mean: {readable_number(blocks['mean_loss'].iloc[-1])}",
        xy=(mids.iloc[-1], blocks["mean_loss"].iloc[-1]),
        xytext=(0, 12),
        textcoords="offset points",
        ha="right",
        color=COLOR_TEXT,
        fontsize=9,
    )

    # --- bottom: % improvement per block -----------------------------------
    gains = blocks.iloc[1:]

    if len(gains):
        ax_gain.bar(
            gains["block"],
            gains["improvement_pct"],
            width=0.8,
            color=COLOR_BAR,
            edgecolor="white",
            linewidth=1,
        )

        ax_gain.axhline(0, color=COLOR_TEXT_2, linewidth=0.8)
        ax_gain.axhline(
            CONVERGED_IMPROVEMENT_PCT,
            color=COLOR_TEXT_2,
            linewidth=1,
            linestyle="--",
        )
        # Linear within +-0.1%, logarithmic beyond: early 10-20% gains and late
        # 0.05% gains stay readable on one axis, and a rise in loss (negative
        # bar) still shows.
        ax_gain.set_yscale(
            "symlog",
            linthresh=CONVERGED_IMPROVEMENT_PCT,
            linscale=0.5,
        )
        ax_gain.yaxis.set_major_formatter(
            matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}%")
        )
        ax_gain.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())

        # Headroom for the bar labels; below zero only as far as the data goes.
        values = gains["improvement_pct"]
        ax_gain.set_ylim(
            min(-CONVERGED_IMPROVEMENT_PCT / 2, values.min() * 1.5),
            max(CONVERGED_IMPROVEMENT_PCT * 3, values.max() * 4),
        )

        last = gains.iloc[-1]
        ax_gain.annotate(
            f"last: {percent(last['improvement_pct'])}",
            xy=(last["block"], last["improvement_pct"]),
            xytext=(0, 6),
            textcoords="offset points",
            ha="center",
            color=COLOR_TEXT,
            fontsize=9,
        )

        first = gains.iloc[0]
        ax_gain.annotate(
            percent(first["improvement_pct"]),
            xy=(first["block"], first["improvement_pct"]),
            xytext=(0, 6),
            textcoords="offset points",
            ha="center",
            color=COLOR_TEXT,
            fontsize=9,
        )

        step = max(1, int(np.ceil(len(gains) / 15)))
        ticks = gains["block"].iloc[::step]

        ax_gain.set_xticks(ticks)
        ax_gain.set_xticklabels(
            [
                epoch_label(int(e))
                for e in gains["epoch_end"].iloc[::step]
            ]
        )
    else:
        ax_gain.text(
            0.5,
            0.5,
            f"Training ran for fewer than {2 * block:,} epochs",
            ha="center",
            va="center",
            transform=ax_gain.transAxes,
            color=COLOR_TEXT_2,
        )

    ax_gain.set_xlabel(
        f"Block of {block:,} epochs (labelled by its last epoch)\n"
        f"Dashed line = {CONVERGED_IMPROVEMENT_PCT:g}%: bars below it mean "
        "training has about levelled off"
    )
    ax_gain.set_ylabel("Loss decrease vs. previous block (%)")
    ax_gain.set_title(
        f"Improvement per {block:,} epochs",
        loc="left",
        color=COLOR_TEXT,
        fontweight="bold",
    )

    for ax in (ax_loss, ax_gain):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color=COLOR_GRID, linewidth=0.8)
        ax.set_axisbelow(True)

    fig.suptitle(
        title,
        x=0.02,
        ha="left",
        color=COLOR_TEXT,
        fontsize=12,
        fontweight="bold",
    )

    fig.savefig(output_png, dpi=150, bbox_inches="tight")
    plt.close(fig)

    return blocks


def training_outcome(losses, blocks):
    """Numbers for the summary: how far training got and whether it levelled off."""

    gains = blocks["improvement_pct"].dropna()
    last_gain = float(gains.iloc[-1]) if len(gains) else np.nan

    return {
        "epochs_run": int(len(losses)),
        "loss_first_epoch": float(losses[0]),
        "loss_last_epoch": float(losses[-1]),
        "loss_last_block_mean": float(blocks["mean_loss"].iloc[-1]),
        "improvement_last_block_pct": last_gain,
        "training_levelled_off": bool(
            len(gains) and last_gain < CONVERGED_IMPROVEMENT_PCT
        ),
    }


def save_spatial_plots(
    adata,
    abundance,
    output_directory,
    sample_id,
):
    """
    Generate basic platform-independent spatial abundance plots.

    These plots use the stored spatial coordinates directly rather than
    depending on the presence of a histology image.
    """

    if "spatial" not in adata.obsm:
        print(
            f"{sample_id}: no adata.obsm['spatial']; "
            "skipping spatial abundance plots."
        )
        return

    coordinates = np.asarray(
        adata.obsm["spatial"]
    )

    if (
        coordinates.ndim != 2
        or coordinates.shape[1] < 2
    ):
        print(
            f"{sample_id}: spatial coordinates have "
            f"unexpected shape {coordinates.shape}; "
            "skipping spatial plots."
        )
        return

    figure_directory = (
        output_directory / "figures"
    )

    figure_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    plot_data = abundance.copy()

    plot_data[
        "total_estimated_cells"
    ] = abundance.sum(axis=1)

    columns_to_plot = [
        "total_estimated_cells"
    ] + list(abundance.columns)

    for column in columns_to_plot:
        values = (
            plot_data[column]
            .to_numpy()
        )

        fig, ax = plt.subplots(
            figsize=(6, 6)
        )

        points = ax.scatter(
            coordinates[:, 0],
            coordinates[:, 1],
            c=values,
            s=8,
            cmap="viridis",
        )

        # Spatial image coordinates typically increase downward.
        ax.invert_yaxis()
        ax.set_aspect("equal")

        ax.set_title(
            f"{sample_id}: {column}"
        )

        ax.set_xlabel("spatial_x")
        ax.set_ylabel("spatial_y")

        plt.colorbar(
            points,
            ax=ax,
            label=column,
        )

        fig.tight_layout()

        safe = "".join(
            ch if ch.isalnum() or ch in "-_" else "_"
            for ch in column
        )

        fig.savefig(
            figure_directory
            / f"{sample_id}_{safe}.png",
            dpi=200,
        )

        plt.close(fig)


def software_versions():
    """Versions of everything that can change the result."""

    import anndata
    import cell2location
    import scanpy
    import scvi
    import torch

    gpu = ""

    if torch.cuda.is_available():
        gpu = torch.cuda.get_device_name(0)

    return {
        "python_version": py_platform.python_version(),
        "cell2location_version": cell2location.__version__,
        "scvi_tools_version": scvi.__version__,
        "torch_version": torch.__version__,
        "anndata_version": anndata.__version__,
        "scanpy_version": scanpy.__version__,
        "numpy_version": np.__version__,
        "pandas_version": pd.__version__,
        "gpu": gpu,
    }


def device_used():
    """What ACCELERATOR resolves to on this computer."""

    import torch

    if ACCELERATOR == "cpu":
        return "cpu"

    if torch.cuda.is_available():
        return "gpu"

    return "cpu"


# =============================================================================
# One section
# =============================================================================

def resolve_path(value, base):
    path = Path(str(value))
    return path if path.is_absolute() else (base / path)


def process_sample(
    row,
    signatures,
    aliases,
    reference_info,
    config_dir,
    output_root,
):
    """Run cell2location for one biological spatial sample."""

    import cell2location
    import scvi

    sample_id = str(
        row["sample_id"]
    )

    input_path = resolve_path(
        row["input"],
        config_dir,
    )

    platform = str(
        row["platform"]
    )

    n_cells_per_location = float(
        row["n_cells_per_location"]
    )

    detection_alpha = float(
        row["detection_alpha"]
    )

    max_epochs = int(
        row["max_epochs"]
    )

    def optional(name):
        value = row.get(name, "")
        return "" if pd.isna(value) else str(value)

    output_directory = (
        output_root / sample_id
    )

    model_directory = (
        output_directory / "model"
    )

    output_h5ad = (
        output_directory
        / f"{sample_id}_cell2location.h5ad"
    )

    summary_file = (
        output_directory
        / f"{sample_id}_summary.csv"
    )

    if (
        output_h5ad.exists()
        and not OVERWRITE
    ):
        print(
            f"\n{sample_id}: output already exists "
            "and OVERWRITE=False. Skipping."
        )

        if summary_file.exists():
            return pd.read_csv(summary_file)

        return None

    if not input_path.exists():
        raise FileNotFoundError(
            f"{sample_id}: input "
            f"not found: {input_path}"
        )

    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    started = dt.datetime.now()
    clock = time.time()

    print("\n" + "=" * 80)
    print(f"SAMPLE: {sample_id}")
    print(f"Dataset: {optional('dataset')}")
    print(f"Platform: {platform}")
    print(f"Input: {input_path}")

    print(
        "N_cells_per_location:",
        n_cells_per_location,
    )

    print(
        "detection_alpha:",
        detection_alpha,
    )

    print(
        "max_epochs:",
        max_epochs,
    )

    print("=" * 80)

    adata = read_section(input_path)

    n_spots_input = adata.n_obs
    n_genes_input = adata.n_vars

    (
        adata_vis,
        cell_state_df,
        shared_genes,
        gene_stats,
    ) = prepare_mapping_data(
        adata,
        signatures,
        aliases,
        sample_id,
    )

    # Record provenance inside the output AnnData.
    adata_vis.uns["reference_version"] = REFERENCE_VERSION
    adata_vis.uns["reference_md5"] = reference_info["reference_md5"]
    adata_vis.uns["sample_id"] = sample_id
    adata_vis.uns["platform"] = platform
    adata_vis.uns["mapping_gene_count"] = len(shared_genes)
    adata_vis.uns["n_cells_per_location"] = n_cells_per_location
    adata_vis.uns["detection_alpha"] = detection_alpha
    adata_vis.uns["cell2location_max_epochs"] = max_epochs

    print(
        f"{sample_id}: setting up "
        "cell2location spatial model..."
    )

    scvi.settings.seed = SEED

    cell2location.models.Cell2location.setup_anndata(
        adata_vis
    )

    model = (
        cell2location.models.Cell2location(
            adata_vis,
            cell_state_df=cell_state_df,
            N_cells_per_location=n_cells_per_location,
            detection_alpha=detection_alpha,
        )
    )

    print(
        f"{sample_id}: starting "
        "cell2location training..."
    )

    model.train(
        max_epochs=max_epochs,
        batch_size=None,
        train_size=1,
        lr=LEARNING_RATE,
        accelerator=ACCELERATOR,
    )

    train_minutes = (time.time() - clock) / 60

    print(
        f"{sample_id}: training complete "
        f"({train_minutes:.1f} min)."
    )

    # Training progress: loss per epoch, % improvement per block.
    losses = (
        model.history["elbo_train"]
        .iloc[:, 0]
        .to_numpy(dtype=float)
    )

    pd.DataFrame({
        "epoch": np.arange(1, len(losses) + 1),
        "elbo_loss": losses,
    }).to_csv(
        output_directory
        / f"{sample_id}_training_history.csv",
        index=False,
    )

    blocks = plot_training_progress(
        losses,
        PROGRESS_BLOCK_EPOCHS,
        output_directory
        / f"{sample_id}_training_progress.png",
        f"{sample_id}: cell2location training",
    )

    blocks.to_csv(
        output_directory
        / f"{sample_id}_training_blocks.csv",
        index=False,
    )

    outcome = training_outcome(losses, blocks)

    model.save(
        str(model_directory),
        overwrite=True,
    )

    posterior_batch_size = min(
        POSTERIOR_BATCH_SIZE,
        adata_vis.n_obs,
    )

    print(
        f"{sample_id}: exporting posterior..."
    )

    adata_vis = model.export_posterior(
        adata_vis,
        sample_kwargs={
            "num_samples":
                POSTERIOR_SAMPLES,
            "batch_size":
                posterior_batch_size,
            "accelerator":
                ACCELERATOR,
            "device":
                DEVICE,
        },
    )

    print(
        f"{sample_id}: posterior export complete."
    )

    cell_types = list(
        adata_vis.uns["mod"]["factor_names"]
    )

    if cell_types != list(cell_state_df.columns):
        raise ValueError(
            f"{sample_id}: the model's cell types differ from the "
            "reference's columns."
        )

    abundance = {
        name: get_obsm_dataframe(
            adata_vis,
            key,
            cell_types,
        )
        for name, key in [
            ("mean", "means_cell_abundance_w_sf"),
            ("q05", "q05_cell_abundance_w_sf"),
            ("q95", "q95_cell_abundance_w_sf"),
        ]
    }

    for name, table in abundance.items():
        table.index.name = "spot_id"
        table.to_csv(
            output_directory
            / f"{sample_id}_abundance_{name}.csv"
        )

    abundance_mean = abundance["mean"]
    totals = abundance_mean.sum(axis=1)

    proportions = abundance_mean.div(
        totals.replace(0, np.nan),
        axis=0,
    )

    proportions.to_csv(
        output_directory
        / f"{sample_id}_proportions.csv"
    )

    with open(
        output_directory
        / f"{sample_id}_mapping_genes.txt",
        "w",
    ) as handle:

        for gene in shared_genes:
            handle.write(
                gene + "\n"
            )

    adata_vis.obs[
        "cell2location_total_mean_abundance"
    ] = totals.to_numpy()

    top_type = abundance_mean.idxmax(axis=1).astype(str)

    adata_vis.obs[
        "cell2location_top_cell_type"
    ] = top_type.to_numpy()

    adata_vis.write_h5ad(
        output_h5ad
    )

    save_spatial_plots(
        adata_vis,
        abundance_mean,
        output_directory,
        sample_id,
    )

    finished = dt.datetime.now()
    mean_props = proportions.mean(axis=0)

    summary = {
        # what was run
        "dataset": optional("dataset"),
        "sample_id": sample_id,
        "patient": optional("patient"),
        "platform": platform,
        "input": str(input_path),
        "status": "done",

        # reference
        "reference_version": REFERENCE_VERSION,
        "reference_file": str(REFERENCE_SIGNATURES),
        "reference_md5": reference_info["reference_md5"],
        "reference_genes": reference_info["reference_genes"],
        "reference_cell_types": len(cell_types),
        "reference_cell_type_names": "; ".join(cell_types),

        # data going in
        "spots_input": n_spots_input,
        "genes_input": n_genes_input,
        "spots_mapped": adata_vis.n_obs,
        "mapping_genes": len(shared_genes),
        **gene_stats,
        "min_shared_genes": MIN_SHARED_GENES,
        "counts_layer": COUNTS_LAYER,

        # model parameters
        "n_cells_per_location": n_cells_per_location,
        "detection_alpha": detection_alpha,
        "max_epochs": max_epochs,
        "learning_rate": LEARNING_RATE,
        "batch_size": "all spots",
        "train_size": 1,
        "posterior_samples": POSTERIOR_SAMPLES,
        "posterior_batch_size": posterior_batch_size,
        "seed": SEED,
        "accelerator": ACCELERATOR,
        "device_used": device_used(),

        # training result
        **outcome,
        "progress_block_epochs": PROGRESS_BLOCK_EPOCHS,
        "levelled_off_threshold_pct": CONVERGED_IMPROVEMENT_PCT,

        # cell-type result
        "mean_total_estimated_cells_per_location": float(totals.mean()),
        "median_total_estimated_cells_per_location": float(totals.median()),
        **{
            f"mean_proportion_{ct}": float(mean_props[ct])
            for ct in cell_types
        },

        # run
        "started": started.isoformat(timespec="seconds"),
        "finished": finished.isoformat(timespec="seconds"),
        "runtime_minutes": round((time.time() - clock) / 60, 2),
        **software_versions(),
        "notes": optional("notes"),
    }

    summary = pd.DataFrame([summary])

    summary.to_csv(
        summary_file,
        index=False,
    )

    print(
        f"{sample_id}: outputs saved to "
        f"{output_directory}"
    )

    return summary


# =============================================================================
# All sections
# =============================================================================

def main():

    import cell2location
    import scvi

    # Optional 2nd argument: the reference signatures, so the script itself needn't be edited.
    global REFERENCE_SIGNATURES
    if len(sys.argv) > 2:
        REFERENCE_SIGNATURES = Path(sys.argv[2])
    REFERENCE_SIGNATURES = REFERENCE_SIGNATURES.resolve()
    if not REFERENCE_SIGNATURES.exists():
        sys.exit(
            f"Reference signature file not found: {REFERENCE_SIGNATURES}\n"
            "Give it as the 2nd argument (or set REFERENCE_SIGNATURES at the top of this script):\n"
            "  python run_cell2location.py <cell2location_config.csv> <bladder_reference_v1_signatures.csv>"
        )

    config_path = (
        Path(sys.argv[1])
        if len(sys.argv) > 1
        else CONFIG_PATH
    ).resolve()

    config_dir = config_path.parent

    output_root = (
        config_dir / "cell2location"
        if OUTPUT_ROOT is None
        else Path(OUTPUT_ROOT)
    )

    np.random.seed(
        SEED
    )

    scvi.settings.seed = (
        SEED
    )

    print(
        "Bladder cancer cell2location "
        "deconvolution"
    )

    print(
        "Config:",
        config_path,
    )

    print(
        "cell2location:",
        cell2location.__version__,
    )

    print(
        "scvi-tools:",
        scvi.__version__,
    )

    print(
        "Accelerator:",
        ACCELERATOR,
        f"(using {device_used()})",
    )

    print()

    signatures = load_signatures(
        REFERENCE_SIGNATURES
    )

    genes_file = (
        Path(REFERENCE_GENES)
        if REFERENCE_GENES is not None
        else REFERENCE_SIGNATURES.parent / "reference_genes.csv"
    )

    aliases = load_gene_aliases(
        genes_file,
        signatures.index,
    )

    reference_info = {
        "reference_md5": file_md5(REFERENCE_SIGNATURES),
        "reference_genes": signatures.shape[0],
    }

    config = load_config(
        config_path
    )

    output_root.mkdir(
        parents=True,
        exist_ok=True,
    )

    all_summaries = []
    failures = []

    for _, row in config.iterrows():

        sample_id = str(
            row["sample_id"]
        )

        try:
            result = process_sample(
                row,
                signatures,
                aliases,
                reference_info,
                config_dir,
                output_root,
            )

            if result is not None:
                all_summaries.append(
                    result
                )

        except Exception as error:

            print(
                f"\nERROR — "
                f"{sample_id}: {error}"
            )

            failures.append(
                {
                    "sample_id":
                        sample_id,

                    "error":
                        repr(error),
                }
            )

    if all_summaries:

        combined = pd.concat(
            all_summaries,
            ignore_index=True,
        )

        combined.to_csv(
            output_root
            / "summary.csv",
            index=False,
        )

    failure_file = output_root / "failures.csv"

    if failures:

        pd.DataFrame(
            failures
        ).to_csv(
            failure_file,
            index=False,
        )

    elif failure_file.exists():
        failure_file.unlink()

    run_info = {
        "config": str(config_path),
        "reference": str(REFERENCE_SIGNATURES),
        "reference_version": REFERENCE_VERSION,
        "reference_md5": reference_info["reference_md5"],
        "seed": SEED,
        "learning_rate": LEARNING_RATE,
        "posterior_samples": POSTERIOR_SAMPLES,
        "accelerator": ACCELERATOR,
        "finished": dt.datetime.now().isoformat(timespec="seconds"),
        **software_versions(),
    }

    with open(
        output_root
        / "run_info.json",
        "w",
    ) as handle:

        json.dump(
            run_info,
            handle,
            indent=2,
        )

    if failures:
        raise RuntimeError(
            f"{len(failures)} sample(s) failed. "
            f"See {failure_file} and the log. "
            "Do not silently ignore failures."
        )

    print(
        "\nALL SAMPLES COMPLETE"
    )


if __name__ == "__main__":
    main()
