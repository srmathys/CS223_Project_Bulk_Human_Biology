# Author: Anjali Chauhan
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Function-based preliminary marker-gene analysis
#
# Purpose:
# Calculate preliminary marker genes from bubble-ready AnnData files.
# Marker genes are calculated using existing cell_type labels while
# keeping the large expression matrices sparse and memory-conscious.


# ---------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse


# ---------------------------------------------------------------------
# Marker-analysis settings
# ---------------------------------------------------------------------

# Number of marker genes retained for each cell type.
TOP_MARKERS = 25

# Cell types with fewer cells than this threshold are skipped.
MIN_CELLS_PER_GROUP = 50

# Number of rows processed at one time.
ROW_CHUNK_SIZE = 5000


# ---------------------------------------------------------------------
# Expression-summary helper function
# ---------------------------------------------------------------------

def summarize_rows(matrix, row_indices, n_vars):
    """
    Calculate expression sums and nonzero counts for selected cells.

    The matrix is processed in chunks so that a large sparse expression
    matrix is never converted into one large dense matrix.

    Parameters
    ----------
    matrix : array-like or sparse matrix
        AnnData expression matrix.
    row_indices : numpy.ndarray
        Row indices for the cells being summarized.
    n_vars : int
        Number of genes.

    Returns
    -------
    expression_sum : numpy.ndarray
        Sum of expression values for each gene.
    nonzero_count : numpy.ndarray
        Number of cells expressing each gene.
    """

    # Store total expression for each gene.
    expression_sum = np.zeros(
        n_vars,
        dtype=np.float64,
    )

    # Store the number of nonzero cells for each gene.
    nonzero_count = np.zeros(
        n_vars,
        dtype=np.int64,
    )

    # Process cells in chunks to reduce memory usage.
    for start in range(
        0,
        len(row_indices),
        ROW_CHUNK_SIZE,
    ):
        chunk_indices = row_indices[
            start:start + ROW_CHUNK_SIZE
        ]

        # Extract only the current chunk of cells.
        block = matrix[
            chunk_indices,
            :,
        ]

        # Use sparse-compatible operations whenever possible.
        if sparse.issparse(block):
            expression_sum += np.asarray(
                block.sum(axis=0)
            ).ravel()

            nonzero_count += np.asarray(
                block.getnnz(axis=0)
            ).ravel()

        else:
            # This branch supports dense matrices in smaller datasets.
            block = np.asarray(block)

            expression_sum += block.sum(
                axis=0
            )

            nonzero_count += np.count_nonzero(
                block,
                axis=0,
            )

    return expression_sum, nonzero_count


# ---------------------------------------------------------------------
# Gene-name helper function
# ---------------------------------------------------------------------

def get_gene_names(adata):
    """
    Return gene symbols when available.

    If gene symbols are not available, use AnnData variable names.
    """

    # Some datasets store readable gene symbols in gene_symbols.
    if "gene_symbols" in adata.var.columns:
        symbols = (
            adata.var["gene_symbols"]
            .astype(str)
            .to_numpy()
        )

        # Use var_names when a gene symbol is missing.
        fallback_names = (
            np.asarray(adata.var_names)
            .astype(str)
        )

        invalid_symbols = (
            (symbols == "")
            | (symbols == "nan")
        )

        symbols[invalid_symbols] = (
            fallback_names[invalid_symbols]
        )

        return symbols

    # Otherwise, use the AnnData variable names directly.
    return (
        np.asarray(adata.var_names)
        .astype(str)
    )


# ---------------------------------------------------------------------
# One-dataset marker workflow
# ---------------------------------------------------------------------

def calculate_markers(input_file, output_dir):
    """
    Calculate preliminary marker genes for one dataset.

    The existing cell_type column is used to define cell groups.
    The input AnnData file is opened in backed mode so the entire
    expression matrix does not need to be loaded into memory.

    Parameters
    ----------
    input_file : pathlib.Path
        Bubble-ready AnnData input file.
    output_dir : pathlib.Path
        Directory where the marker CSV will be saved.

    Returns
    -------
    pathlib.Path or None
        Path to the generated CSV, or None if processing is skipped.
    """

    # Create a marker CSV with the same dataset name.
    output_file = (
        output_dir
        / f"{input_file.stem}_preliminary_markers.csv"
    )

    print(f"\nReading: {input_file.name}")

    # Backed mode keeps the large expression matrix on disk.
    adata = ad.read_h5ad(
        input_file,
        backed="r",
    )

    # Marker calculation requires a cell_type column.
    if "cell_type" not in adata.obs.columns:
        print(
            "Skipped: no cell_type column found."
        )
        return None

    # Convert cell-type labels to a NumPy array.
    labels = (
        adata.obs["cell_type"]
        .astype(str)
        .to_numpy()
    )

    # Identify the unique cell types and their cell counts.
    groups, group_counts = np.unique(
        labels,
        return_counts=True,
    )

    # Exclude very small groups because their markers may be unstable.
    valid_groups = [
        group
        for group, count in zip(
            groups,
            group_counts,
        )
        if count >= MIN_CELLS_PER_GROUP
    ]

    print("Shape:", adata.shape)
    print(
        "Cell types retained:",
        len(valid_groups),
    )

    # Store references to the expression matrix and dimensions.
    matrix = adata.X
    n_cells, n_vars = adata.shape

    # Use gene symbols when available.
    gene_names = get_gene_names(adata)

    # Create indices for all cells.
    all_indices = np.arange(n_cells)

    print(
        "Calculating overall expression summaries..."
    )

    # Calculate total expression and detection across all cells.
    total_sum, total_nonzero = summarize_rows(
        matrix,
        all_indices,
        n_vars,
    )

    # Store marker results for all cell types.
    results = []

    # Calculate markers separately for each cell type.
    for group_number, group in enumerate(
        valid_groups,
        start=1,
    ):
        print(
            f"Processing {group_number}/"
            f"{len(valid_groups)}: {group}"
        )

        # Indices of cells in the current cell type.
        group_indices = np.flatnonzero(
            labels == group
        )

        # Indices of cells outside the current cell type.
        rest_indices = np.flatnonzero(
            labels != group
        )

        # Summarize expression within the target cell type.
        group_sum, group_nonzero = summarize_rows(
            matrix,
            group_indices,
            n_vars,
        )

        group_size = len(group_indices)
        rest_size = len(rest_indices)

        # Calculate average expression within the target group.
        group_mean = (
            group_sum / group_size
        )

        # Calculate expression outside the target group
        # using the overall totals.
        rest_sum = total_sum - group_sum
        rest_nonzero = total_nonzero - group_nonzero

        rest_mean = (
            rest_sum / max(rest_size, 1)
        )

        # Calculate the fraction of cells expressing each gene.
        group_fraction = (
            group_nonzero / group_size
        )

        rest_fraction = (
            rest_nonzero / max(rest_size, 1)
        )

        # Calculate the difference in mean expression.
        mean_difference = (
            group_mean - rest_mean
        )

        # Combine expression difference and detection frequency
        # into a preliminary marker score.
        marker_score = (
            mean_difference
            * np.log2(
                (group_fraction + 0.01)
                / (rest_fraction + 0.01)
            )
        )

        # Retain genes expressed in at least 5 percent of the
        # target cell type and expressed more strongly there.
        eligible = (
            (mean_difference > 0)
            & (group_fraction >= 0.05)
        )

        candidate_indices = np.flatnonzero(
            eligible
        )

        # If no genes pass the filter, use the highest scoring genes.
        if len(candidate_indices) == 0:
            candidate_indices = np.argsort(
                marker_score
            )[::-1]

        # Rank eligible genes by marker score.
        ranked_indices = candidate_indices[
            np.argsort(
                marker_score[candidate_indices]
            )[::-1]
        ]

        # Save the top marker genes for the current cell type.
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
                    "mean_expression_in_group": (
                        group_mean[gene_index]
                    ),
                    "mean_expression_outside_group": (
                        rest_mean[gene_index]
                    ),
                    "mean_difference": (
                        mean_difference[gene_index]
                    ),
                    "fraction_in_group": (
                        group_fraction[gene_index]
                    ),
                    "fraction_outside_group": (
                        rest_fraction[gene_index]
                    ),
                    "marker_score": (
                        marker_score[gene_index]
                    ),
                }
            )

    # Convert the results into a table.
    markers = pd.DataFrame(results)

    # Save the marker table as a CSV file.
    markers.to_csv(
        output_file,
        index=False,
    )

    print(f"Saved: {output_file}")
    print(
        f"Rows written: {len(markers)}"
    )

    return output_file


# ---------------------------------------------------------------------
# Complete marker pipeline
# ---------------------------------------------------------------------

def run_marker_pipeline(
    input_dir=None,
    output_dir=None,
):
    """
    Calculate preliminary markers for all bubble-ready datasets.

    Parameters
    ----------
    input_dir : pathlib.Path or None
        Directory containing bubble-ready .h5ad files.
    output_dir : pathlib.Path or None
        Directory where marker CSV files will be saved.

    Returns
    -------
    list[pathlib.Path]
        Paths to the generated marker CSV files.
    """

    # Use the project directory when no directory is supplied.
    project_dir = Path(__file__).resolve().parent

    # Default input directory contains the bubble-ready files.
    if input_dir is None:
        input_dir = (
            project_dir
            / "output"
            / "bubble_ready"
        )
    else:
        input_dir = Path(input_dir)

    # Default output directory is the same as the input directory.
    if output_dir is None:
        output_dir = input_dir
    else:
        output_dir = Path(output_dir)

    # Create the output directory if necessary.
    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    # Find all standardized bubble-ready AnnData files.
    input_files = sorted(
        input_dir.glob(
            "*_bubble_ready.h5ad"
        )
    )

    if not input_files:
        raise RuntimeError(
            "No bubble-ready .h5ad files were found."
        )

    output_files = []

    # Process each dataset sequentially.
    for input_file in input_files:
        output_file = calculate_markers(
            input_file,
            output_dir,
        )

        if output_file is not None:
            output_files.append(output_file)

    print(
        "\nPreliminary marker analysis complete."
    )

    return output_files


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

# This allows the module to be imported by main.py without
# automatically running the marker pipeline.
if __name__ == "__main__":
    run_marker_pipeline()