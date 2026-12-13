import gc
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
from scipy import sparse


PROJECT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = PROJECT_DIR / "output"
BUBBLE_READY_DIR = OUTPUT_DIR / "bubble_ready"

N_PCS = 50
N_TOP_GENES = 2000
BUBBLE_READY_DIR.mkdir(parents=True, exist_ok=True)

def detect_and_prepare_expression(adata):
    """Normalize raw counts but leave log-normalized data unchanged."""

    if sparse.issparse(adata.X):
        values = adata.X.data
    else:
        values = np.asarray(adata.X).ravel()

    if values.size == 0:
        raise RuntimeError("The expression matrix contains no values.")

    sample = values[: min(values.size, 1_000_000)]

    minimum = float(sample.min())
    maximum = float(sample.max())
    integer_like = np.allclose(sample, np.round(sample))

    is_raw_counts = (
        minimum >= 0
        and maximum > 100
        and integer_like
    )

    if is_raw_counts:
        print("Raw integer counts detected.")
        print("Normalizing to 10,000 counts per cell and applying log1p.")

        sc.pp.normalize_total(
            adata,
            target_sum=10_000,
        )
        sc.pp.log1p(adata)

        return "raw_counts_normalized"

    print("Data appear to be already normalized/log-transformed.")
    return "already_normalized"

def prepare_one_dataset(input_file):
    output_file = (
        BUBBLE_READY_DIR
        / f"{input_file.stem}_bubble_ready.h5ad"
    )

    print(f"\nReading: {input_file.name}")

    # This loads one dataset at a time.
    adata = sc.read_h5ad(input_file)

    print("Original shape:", adata.shape)

    expression_state = detect_and_prepare_expression(adata)
    print("Expression state:", expression_state)

    # Remove old PCA and PCA metadata.
    if "X_pca" in adata.obsm:
        del adata.obsm["X_pca"]

    if "pca" in adata.uns:
        del adata.uns["pca"]

    # Remove embeddings that may depend on the old PCA.
    for key in ["X_umap", "X_harmony"]:
        if key in adata.obsm:
            del adata.obsm[key]

    for key in ["umap", "neighbors"]:
        if key in adata.uns:
            del adata.uns[key]

    for key in ["connectivities", "distances"]:
        if key in adata.obsp:
            del adata.obsp[key]

    print("Calculating highly variable genes...")

    sc.pp.highly_variable_genes(
        adata,
        n_top_genes=N_TOP_GENES,
        flavor="seurat",
        subset=False,
    )

    print(
        "Highly variable genes:",
        int(adata.var["highly_variable"].sum()),
    )
    print("Calculating new PCA...")

    # zero_center=False keeps the sparse matrix memory-safe.
    sc.tl.pca(
        adata,
        n_comps=N_PCS,
        zero_center=False,
        svd_solver="arpack",
        use_highly_variable=True,
    )

    print("New PCA shape:", adata.obsm["X_pca"].shape)
    print(
        "Variance ratio length:",
        len(adata.uns["pca"]["variance_ratio"]),
    )
    ad.settings.allow_write_nullable_strings = True
    adata.write_h5ad(
        output_file,
        compression="gzip",
        compression_opts=4,
    )

    print(f"Saved: {output_file}")

    del adata
    gc.collect()


def main():
    input_files = sorted(OUTPUT_DIR.glob("*_processed.h5ad"))

    if len(input_files) != 4:
        raise RuntimeError(
            f"Expected 4 processed files, found {len(input_files)}."
        )

    for input_file in input_files:
        prepare_one_dataset(input_file)

    print("\nBubble-tree PCA preparation complete.")


if __name__ == "__main__":
    main()