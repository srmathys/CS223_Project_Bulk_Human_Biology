# Author: Anjali Chauhan
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Function-based PCA and highly variable gene preparation
#
# Purpose:
# Prepare standardized bubble-tree AnnData files by:
# - Detecting raw-count versus log-normalized data
# - Normalizing raw counts when necessary
# - Selecting the top 2,000 highly variable genes
# - Recalculating 50-component PCA
# - Saving PCA variance information
# The processed AnnData files are updated in place with standardized
# HVG and PCA information.

# ---------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------

import gc
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
from scipy import sparse


# ---------------------------------------------------------------------
# Default settings
# ---------------------------------------------------------------------

N_PCS = 50
N_TOP_GENES = 2000


# ---------------------------------------------------------------------
# Expression-state detection
# ---------------------------------------------------------------------

def detect_and_prepare_expression(adata):
    """
    Detect whether adata.X contains raw counts or normalized data.

    Raw integer-count data are normalized to 10,000 counts per cell and
    log-transformed. Already normalized or log-transformed data are left
    unchanged.

    Returns
    -------
    str
        Description of the detected expression state.
    """

    # Extract nonzero values without densifying a sparse matrix.
    if sparse.issparse(adata.X):
        values = adata.X.data
    else:
        values = np.asarray(adata.X).ravel()

    if values.size == 0:
        raise RuntimeError(
            "The expression matrix contains no values."
        )
    print(values.size)
    # Inspect at most one million values for efficient detection.
    sample = values[
        : min(values.size, 1_000_000)]
    print(sample)
    minimum = float(sample.min())
    maximum = float(sample.max())

    # Raw count matrices usually contain integer-like values.
    integer_like = np.allclose(
        sample,
        np.round(sample),
    )

    # The large maximum threshold helps distinguish raw counts
    # from log-transformed expression values.
    is_raw_counts = (
        minimum >= 0
        and maximum > 100
        and integer_like
    )

    if is_raw_counts:
        print("Raw integer counts detected.")
        print(
            "Normalizing to 10,000 counts per cell "
            "and applying log1p."
        )

        # Normalize each cell to the same total count.
        sc.pp.normalize_total(
            adata,
            target_sum=10_000,
        )

        # Apply the log1p transformation once.
        sc.pp.log1p(adata)

        return "raw_counts_normalized"

    print(
        "Data appear to be already "
        "normalized/log-transformed."
    )

    return "already_normalized"


# ---------------------------------------------------------------------
# Remove outdated dimensionality-reduction results
# ---------------------------------------------------------------------

def remove_old_embeddings(adata):
    """
    Remove old PCA and embeddings that may depend on old PCA values.

    The processed files will contain freshly calculated PCA values.
    """

    # Remove the previous PCA coordinate matrix.
    if "X_pca" in adata.obsm:
        del adata.obsm["X_pca"]

    # Remove the previous PCA metadata.
    if "pca" in adata.uns:
        del adata.uns["pca"]

    # Remove embeddings that may have been calculated from old PCA.
    for key in [
        "X_umap",
        "X_harmony",
    ]:
        if key in adata.obsm:
            del adata.obsm[key]

    # Remove metadata associated with old embeddings.
    for key in [
        "umap",
        "neighbors",
    ]:
        if key in adata.uns:
            del adata.uns[key]

    # Remove old graph matrices.
    for key in [
        "connectivities",
        "distances",
    ]:
        if key in adata.obsp:
            del adata.obsp[key]


# ---------------------------------------------------------------------
# Prepare one dataset
# ---------------------------------------------------------------------

def prepare_one_dataset(
    input_file,
    output_dir,
    n_pcs=N_PCS,
    n_top_genes=N_TOP_GENES,
):
    """
    Prepare one dataset for bubble-tree analysis.

    Parameters
    ----------
    input_file : pathlib.Path
        Processed AnnData file to update.
    output_dir : pathlib.Path
        Directory containing the processed AnnData files.
    n_pcs : int
        Number of PCA components.
    n_top_genes : int
        Number of highly variable genes.

    Returns
    -------
    pathlib.Path
        Path to the updated processed file.
    """

    input_file = Path(input_file)
    output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )
    # Overwrite the processed file with the standardized PCA version.
    output_file = output_dir / input_file.name

    print(f"\nReading: {input_file.name}")

    # Load one dataset at a time.
    adata = ad.read_h5ad(input_file)

    print("Original shape:", adata.shape)

    # Detect and prepare the expression matrix.
    expression_state = (
        detect_and_prepare_expression(adata)
    )

    print(
        "Expression state:",
        expression_state,
    )

    # Remove old PCA and dependent embeddings.
    remove_old_embeddings(adata)

    # Calculate highly variable genes from the current
    # normalized/log-transformed expression values.
    print(
        "Calculating highly variable genes..."
    )

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=n_top_genes,
        flavor="seurat",
        subset=False,
    )

    hvg_count = int(
        adata.var["highly_variable"].sum()
    )

    print(
        "Highly variable genes:",
        hvg_count,
    )

    # Calculate PCA using only the selected HVGs.
    print("Calculating new PCA...")

    sc.tl.pca(
        adata,
        n_comps=n_pcs,
        zero_center=False,
        svd_solver="arpack",
        mask_var="highly_variable",
    )

    print(
        "New PCA shape:",
        adata.obsm["X_pca"].shape,
    )

    print(
        "Variance ratio length:",
        len(adata.uns["pca"]["variance_ratio"]),
    )

    # Allow newer pandas nullable-string columns to be written.
    ad.settings.allow_write_nullable_strings = True

    # Save the updated processed AnnData file with compression.
    adata.write_h5ad(
        output_file,
        compression="gzip",
        compression_opts=4,
    )

    print(f"Saved: {output_file}")

    # Release memory before the next dataset.
    del adata
    gc.collect()

    return output_file


# ---------------------------------------------------------------------
# Complete PCA/HVG pipeline
# ---------------------------------------------------------------------

def run_pca_pipeline(
    input_dir=None,
    output_dir=None,
    n_pcs=N_PCS,
    n_top_genes=N_TOP_GENES,
):
    """
    Prepare all processed datasets for bubble-tree analysis.

    Parameters may be supplied by main.py, allowing the pipeline to use
    different input and output directories.
    """

    project_dir = Path(__file__).resolve().parent

    # Default input directory contains processed AnnData files.
    if input_dir is None:
        input_dir = project_dir / "output/processed"
    else:
        input_dir = Path(input_dir)

    # Save the standardized files directly in output.
    if output_dir is None:
        output_dir = project_dir / "output/processed"
    else:
        output_dir = Path(output_dir)

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Find the four processed AnnData datasets.
    input_files = sorted(
        input_dir.glob(
            "*_processed.h5ad"
        )
    )
    print(f"Found {len(input_files)} input files to run PCA analysis")
    if len(input_files) != 4:
        raise RuntimeError(
            f"Expected 4 processed files, "
            f"found {len(input_files)}."
        )

    output_files = []

    # Process datasets sequentially to reduce memory pressure.
    for input_file in input_files:
        output_file = prepare_one_dataset(
            input_file=input_file,
            output_dir=output_dir,
            n_pcs=n_pcs,
            n_top_genes=n_top_genes,
        )

        output_files.append(output_file)

    print(
        "\nProcessed PCA preparation complete."
    )

    return output_files


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

# This allows main.py to import run_pca_pipeline() without
# automatically recalculating PCA.

if __name__ == "__main__":
    run_pca_pipeline()
