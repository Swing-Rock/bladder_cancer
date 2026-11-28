"""Second half of export_h5ad.R: takes the .h5ad whose X BPCells has just written,
and writes the final file with obs / var / obsm / uns added, then re-opens it with
anndata to check it.

    python export_h5ad_finish.py <file.h5ad> <tmp_dir>

Not meant to be run on its own; export_h5ad.R calls it.

BPCells stores the sparse index arrays as uint32 (indices) and int64 (indptr);
scanpy needs both to have the same signed type, so they are rewritten as int32
(int64 if the matrix is too big for that). X/data is copied as is (no recompression).
"""
import json
import os
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

try:
    from anndata.io import write_elem
except ImportError:  # anndata < 0.11
    from anndata.experimental import write_elem

h5ad, tmp = Path(sys.argv[1]), Path(sys.argv[2])
final_tmp = h5ad.with_name(h5ad.stem + ".writing.h5ad")
if final_tmp.exists():                                  # left over from a failed run
    final_tmp.unlink()
BLOCK = 50_000_000

# ---- metadata from export_h5ad.R ------------------------------------------------
obs = pd.read_csv(tmp / "obs.csv", low_memory=False).set_index("cell")
obs.index.name = None
for c in obs.columns:
    if obs[c].dtype == object:
        obs[c] = obs[c].astype("category")

var = pd.read_csv(tmp / "var.csv", keep_default_na=False, na_values=[""]).set_index("gene_id")
var.index.name = None
var["gene_symbol"] = var["gene_symbol"].fillna(pd.Series(var.index, index=var.index))
for c in ("highly_variable", "in_all_datasets"):
    var[c] = var[c].astype(str).str.upper().eq("TRUE")
var["n_datasets"] = var["n_datasets"].fillna(0).astype(int)
var["datasets"] = var["datasets"].astype("category")

obsm = {}
for f in sorted(tmp.glob("obsm_*.csv")):
    obsm[f.stem[len("obsm_"):]] = pd.read_csv(f).to_numpy(dtype=np.float32)

with open(tmp / "uns.json") as fh:
    uns = json.load(fh)
uns["pca"] = {k: np.asarray(v, dtype=np.float64) for k, v in uns["pca"].items()}


def names(group):
    idx = group.attrs.get("_index", "_index")
    return [x.decode() if isinstance(x, bytes) else x for x in group[idx][:]]


# ---- write the final file -------------------------------------------------------
with h5py.File(h5ad, "r") as src, h5py.File(final_tmp, "w") as dst:
    for k, v in src.attrs.items():
        dst.attrs[k] = v
    dst.attrs.setdefault("encoding-type", "anndata")
    dst.attrs.setdefault("encoding-version", "0.1.0")

    Xs = src["X"]
    n_obs, n_var = (int(x) for x in Xs.attrs["shape"])
    if (n_obs, n_var) != (len(obs), len(var)):
        sys.exit(f"X is {n_obs} x {n_var} but metadata is {len(obs)} x {len(var)}")
    if names(src["obs"]) != list(obs.index) or names(src["var"]) != list(var.index):
        sys.exit("cell or gene order in X does not match the metadata")

    Xd = dst.create_group("X")
    for k, v in Xs.attrs.items():
        Xd.attrs[k] = v
    Xd.attrs["shape"] = np.array([n_obs, n_var], dtype=np.int64)
    src.copy(Xs["data"], Xd, "data")                      # compressed chunks copied as they are

    nnz = Xs["indices"].shape[0]
    itype = np.int32 if max(nnz, n_var) < np.iinfo(np.int32).max else np.int64
    for key in ("indices", "indptr"):
        d = Xs[key]
        chunk = (max(1, min(d.chunks[0] if d.chunks else 65536, d.shape[0])),)
        new = Xd.create_dataset(key, shape=d.shape, dtype=itype, chunks=chunk,
                                compression="gzip", compression_opts=4)
        for start in range(0, d.shape[0], BLOCK):
            stop = min(start + BLOCK, d.shape[0])
            new[start:stop] = d[start:stop].astype(itype)

    write_elem(dst, "obs", obs)
    write_elem(dst, "var", var)
    write_elem(dst, "obsm", obsm)
    write_elem(dst, "uns", uns)
    for key in ("varm", "obsp", "varp", "layers"):
        write_elem(dst, key, {})

os.replace(final_tmp, h5ad)

# ---- check: open it the normal way (backed, so X stays on disk) ------------------
a = ad.read_h5ad(h5ad, backed="r")
print(a)
print("X:", type(a.X).__name__, " index dtype:", itype.__name__, " obsm:", {k: v.shape for k, v in a.obsm.items()})
print("Harmony batch:", a.uns["merge_info"]["harmony_batch"], " dims:", a.uns["merge_info"]["harmony_dims"],
      " excluded:", a.uns["merge_info"]["excluded_datasets"])
a.file.close()
