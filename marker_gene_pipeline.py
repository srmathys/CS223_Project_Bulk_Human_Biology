from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


PROJECT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = PROJECT_DIR / "output" / "bubble_ready"

TOP_MARKERS = 25
MIN_CELLS_PER_GROUP = 50
ROW_CHUNK_SIZE = 5000


def summarize_rows(matrix, row_indices, n_vars):
    """Calculate sparse-compatible sums and nonzero counts."""
    sums = np.zeros(n_vars, dtype=np.float64)
    nonzero = np.zeros(n_vars, dtype=np.int64)

    for start in range(0, len(row_indices), ROW_CHUNK_SIZE):
        chunk_indices = row_indices[start:start + ROW_CHUNK_SIZE]
        block = matrix[chunk_indices, :]

        if sparse.issparse(block):
            sums += np.asarray(block.sum(axis=0)).ravel()
            nonzero += np.asarray(block.getnnz(axis=0)).ravel()
        else:
            block = np.asarray(block)
            sums += block.sum(axis=0)
            nonzero += np.count_nonzero(block, axis=0)

    return sums, nonzero


def get_gene_names(adata):
    """Use gene symbols when available; otherwise use AnnData variable names."""
    if "gene_symbols" in adata.var.columns:
        symbols = adata.var["gene_symbols"].astype(str).to_numpy()
        symbols = np.where(
            (symbols == "") | (symbols == "nan"),
            np.asarray(adata.var_names).astype(str),
            symbols,
        )
        return symbols

    return np.asarray(adata.var_names).astype(str)


def calculate_markers(input_file):
    """Calculate preliminary markers using the cell_type column."""
    output_file = OUTPUT_DIR / (
        f"{input_file.stem}_preliminary_markers.csv"
    )

    print(f"\nReading: {input_file.name}")
    adata = ad.read_h5ad(input_file, backed="r")

    if "cell_type" not in adata.obs.columns:
        print("Skipped: no cell_type column found.")
        return

    labels = adata.obs["cell_type"].astype(str).to_numpy()
    groups, group_counts = np.unique(labels, return_counts=True)

    valid_groups = [
        group
        for group, count in zip(groups, group_counts)
        if count >= MIN_CELLS_PER_GROUP
    ]

    print(f"Shape: {adata.shape}")
    print(f"Cell types retained: {len(valid_groups)}")

    matrix = adata.X
    n_cells, n_vars = adata.shape
    gene_names = get_gene_names(adata)

    all_indices = np.arange(n_cells)

    print("Calculating overall expression summaries...")
    total_sum, total_nonzero = summarize_rows(
        matrix,
        all_indices,
        n_vars,
    )

    results = []

    for group_number, group in enumerate(valid_groups, start=1):
        print(
            f"Processing {group_number}/{len(valid_groups)}: "
            f"{group}"
        )

        group_indices = np.flatnonzero(labels == group)
        rest_indices = np.flatnonzero(labels != group)

        group_sum, group_nonzero = summarize_rows(
            matrix,
            group_indices,
            n_vars,
        )

        group_size = len(group_indices)
        rest_size = len(rest_indices)

        group_mean = group_sum / group_size
        rest_sum = total_sum - group_sum
        rest_nonzero = total_nonzero - group_nonzero

        rest_mean = rest_sum / max(rest_size, 1)

        group_fraction = group_nonzero / group_size
        rest_fraction = rest_nonzero / max(rest_size, 1)

        mean_difference = group_mean - rest_mean

        marker_score = mean_difference * np.log2(
            (group_fraction + 0.01) / (rest_fraction + 0.01)
        )

        eligible = (
            (mean_difference > 0)
            & (group_fraction >= 0.05)
        )

        candidate_indices = np.flatnonzero(eligible)

        if len(candidate_indices) == 0:
            candidate_indices = np.argsort(marker_score)[::-1]

        ranked_indices = candidate_indices[
            np.argsort(marker_score[candidate_indices])[::-1]
        ]

        for rank, gene_index in enumerate(
            ranked_indices[:TOP_MARKERS],
            start=1,
        ):
            results.append(
                {
                    "grouping_column": "cell_type",
                    "cell_type": group,
                    "group_size": group_size,
                    "gene": gene_names[gene_index],
                    "rank": rank,
                    "mean_expression_in_group": group_mean[gene_index],
                    "mean_expression_outside_group": rest_mean[
                        gene_index
                    ],
                    "mean_difference": mean_difference[gene_index],
                    "fraction_in_group": group_fraction[gene_index],
                    "fraction_outside_group": rest_fraction[gene_index],
                    "marker_score": marker_score[gene_index],
                }
            )

    markers = pd.DataFrame(results)
    markers.to_csv(output_file, index=False)

    print(f"Saved: {output_file}")
    print(f"Rows written: {len(markers)}")


def main():
    input_files = sorted(OUTPUT_DIR.glob("*_bubble_ready.h5ad"))

    if not input_files:
        raise RuntimeError(
            "No processed .h5ad files were found in the output directory."
        )

    for input_file in input_files:
        calculate_markers(input_file)

    print("\nPreliminary marker analysis complete.")


if __name__ == "__main__":
    main()