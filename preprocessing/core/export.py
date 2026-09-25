"""Shared CoGAPS-only export with the frozen on-disk contract."""

from __future__ import annotations

from pathlib import Path
from types import ModuleType

import h5py
import numpy as np
import pandas as pd
from scipy import sparse as sp


COGAPS_OUTPUT = "cogaps_input.h5ad"
EXCLUDED_CELLS = "cogaps_excluded_cells.tsv"
METADATA_FILE = "cell_metadata.csv"


def _write_genes_x_cells_h5ad(path: Path, matrix, gene_names, barcodes) -> None:
    """Write the exact CSR HDF5 schema consumed at the CoGAPS boundary."""
    matrix = matrix.tocsr()
    expected_shape = (len(gene_names), len(barcodes))
    if matrix.shape != expected_shape:
        raise AssertionError(f"shape {matrix.shape} != {expected_shape}")
    with h5py.File(path, "w") as handle:
        group = handle.create_group("X")
        group.attrs["encoding-type"] = "csr_matrix"
        group.attrs["encoding-version"] = "0.1.0"
        group.attrs["shape"] = np.asarray(matrix.shape, dtype=np.int64)
        group.create_dataset("data", data=matrix.data.astype(np.float32), compression="gzip")
        group.create_dataset("indices", data=matrix.indices.astype(np.int32), compression="gzip")
        group.create_dataset("indptr", data=matrix.indptr.astype(np.int32), compression="gzip")
        group.create_dataset("shape", data=np.asarray(matrix.shape, dtype=np.int64))
        handle.create_dataset("var/_index", data=np.asarray(list(gene_names), dtype="S"))
        handle.create_dataset("obs/_index", data=np.asarray(list(barcodes), dtype="S"))


def _metadata_columns(module: ModuleType, adata) -> list[str]:
    core = [
        "sample_id", "patient_id", "n_genes_by_counts", "total_counts",
        "pct_counts_mt", "is_malignant", "cnv_available", "celltype_method",
    ]
    optional = [
        getattr(module, "CELLTYPE_COL", "cell_type"), "cell_type_rough", "cnv_score",
        "majority_voting", "epi_score", "immune_score",
    ]
    for name in ("SUBTYPE_COL", "SAMPLE_SUBTYPE_OUT_COL"):
        value = getattr(module, name, None)
        if value:
            optional.append(value)
    if "X_pca_harmony" in adata.obsm:
        adata.obs["harmony_pc1"] = adata.obsm["X_pca_harmony"][:, 0]
        adata.obs["harmony_pc2"] = adata.obsm["X_pca_harmony"][:, 1]
        optional.extend(["harmony_pc1", "harmony_pc2"])
    return [column for column in dict.fromkeys(core + optional) if column in adata.obs]


def export_cogaps(module: ModuleType, adata, cogaps_genes: list[str], output_dir: Path) -> tuple[int, int]:
    """Export only the CoGAPS matrix and its co-ordered provenance artifacts."""
    if len(cogaps_genes) != module.N_COGAPS_GENES:
        raise ValueError(
            f"Expected {module.N_COGAPS_GENES} CoGAPS genes, got {len(cogaps_genes)}."
        )
    sub = adata[:, cogaps_genes]
    cells_by_genes = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
    nonempty = np.asarray(cells_by_genes.sum(axis=1)).ravel() > 0
    excluded = pd.DataFrame({
        "barcode": sub.obs_names[~nonempty].astype(str),
        "reason": "zero_on_cogaps_top3000",
    })
    excluded.to_csv(output_dir / EXCLUDED_CELLS, sep="\t", index=False)

    cells_by_genes = cells_by_genes[nonempty]
    barcodes = sub.obs_names[nonempty].to_numpy().astype(str)
    genes_by_cells = cells_by_genes.T.tocsr()
    if genes_by_cells.nnz and genes_by_cells.data.min() < 0:
        raise AssertionError("FATAL: negative values in CoGAPS output.")
    _write_genes_x_cells_h5ad(
        output_dir / COGAPS_OUTPUT, genes_by_cells, cogaps_genes, barcodes
    )

    metadata = adata.obs.loc[barcodes, _metadata_columns(module, adata)].copy()
    metadata["cogaps_included"] = True
    metadata.index.name = "barcode"
    if not np.array_equal(metadata.index.to_numpy(dtype=str), barcodes):
        raise AssertionError("CoGAPS matrix and metadata barcode order diverged.")
    metadata.to_csv(output_dir / METADATA_FILE)
    return genes_by_cells.shape
