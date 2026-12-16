"""
Author: Anjali Chauhan and Carly Hilvert
Class: CS223
Project: Making Bulk Human Biology Computable

Step 2.2: Pharmacogenomic Integration and Feature Engineering

This script:
1. Loads bubble-node centroid expression.
2. Loads bulk cell-line expression.
3. Loads drug-sensitivity values.
4. Aligns genes and cell lines.
5. Calculates Spearman correlations.
6. Generates predicted drug-sensitivity scores for each bubble.

Lower predicted IC50 or AUC values generally indicate greater sensitivity.
"""

from pathlib import Path
import argparse

import numpy as np
import pandas as pd


MIN_COMMON_GENES = 50
DEFAULT_MIN_CORRELATION = 0.0
DEFAULT_TEMPERATURE = 0.1


def normalize_gene_names(names):
    """Standardize gene identifiers for matching across datasets."""
    return (
        pd.Index(names)
        .astype(str)
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
        .str.upper()
    )


def normalize_cell_names(names):
    """Standardize cell-line identifiers."""
    return pd.Index(names).astype(str).str.strip()


def load_node_expression(centroid_file):
    """
    Convert the long-format centroid CSV into a gene-by-node matrix.

    Required columns:
        node_id
        gene
        mean_expression
    """

    centroid_file = Path(centroid_file)
    centroids = pd.read_csv(centroid_file)

    required_columns = {
        "node_id",
        "gene",
        "mean_expression",
    }

    missing_columns = required_columns - set(centroids.columns)

    if missing_columns:
        raise ValueError(
            f"Centroid file is missing columns: "
            f"{sorted(missing_columns)}"
        )

    node_expression = centroids.pivot_table(
        index="gene",
        columns="node_id",
        values="mean_expression",
        aggfunc="mean",
    )

    node_expression.index = normalize_gene_names(
        node_expression.index
    )

    node_expression = node_expression.groupby(
        node_expression.index
    ).mean()

    return node_expression


def load_expression_matrix(expression_file):
    """
    Load a bulk expression matrix.

    Expected format:
        first column = gene
        remaining columns = cell lines
    """

    expression_file = Path(expression_file)

    expression = pd.read_csv(
        expression_file,
        index_col=0,
    )

    expression.index = normalize_gene_names(
        expression.index
    )

    expression.columns = normalize_cell_names(
        expression.columns
    )

    expression = expression.apply(
        pd.to_numeric,
        errors="coerce",
    )

    expression = expression.groupby(
        expression.index
    ).mean()

    expression = expression.dropna(
        axis=0,
        how="all",
    )

    expression = expression.dropna(
        axis=1,
        how="all",
    )

    return expression


def load_drug_sensitivity_matrix(sensitivity_file):
    """
    Load a drug-sensitivity matrix.

    Expected format:
        first column = drug name
        remaining columns = cell lines
    """

    sensitivity_file = Path(sensitivity_file)

    sensitivity = pd.read_csv(
        sensitivity_file,
        index_col=0,
    )

    sensitivity.columns = normalize_cell_names(
        sensitivity.columns
    )

    sensitivity = sensitivity.apply(
        pd.to_numeric,
        errors="coerce",
    )

    sensitivity = sensitivity.dropna(
        axis=0,
        how="all",
    )

    sensitivity = sensitivity.dropna(
        axis=1,
        how="all",
    )

    return sensitivity


def align_inputs(
    node_expression,
    bulk_expression,
    drug_sensitivity,
):
    """Align genes and cell lines across all input matrices."""

    common_genes = node_expression.index.intersection(
        bulk_expression.index
    )

    if len(common_genes) < MIN_COMMON_GENES:
        raise ValueError(
            f"Only {len(common_genes)} common genes were found. "
            f"At least {MIN_COMMON_GENES} are required."
        )

    common_cells = bulk_expression.columns.intersection(
        drug_sensitivity.columns
    )

    if len(common_cells) == 0:
        raise ValueError(
            "No shared cell lines were found between bulk "
            "expression and drug-sensitivity data."
        )

    node_aligned = node_expression.loc[common_genes]
    bulk_aligned = bulk_expression.loc[
        common_genes,
        common_cells,
    ]
    sensitivity_aligned = drug_sensitivity.loc[
        :,
        common_cells,
    ]

    return (
        node_aligned,
        bulk_aligned,
        sensitivity_aligned,
    )


def calculate_correlations(
    node_expression,
    bulk_expression,
):
    """
    Calculate Spearman correlations between each bubble and each
    reference cell line.
    """

    combined = pd.concat(
        [
            node_expression,
            bulk_expression,
        ],
        axis=1,
    )

    ranked = combined.rank(
        axis=0,
        method="average",
    )

    correlations = ranked.corr()

    node_names = list(node_expression.columns)
    cell_names = list(bulk_expression.columns)

    return correlations.loc[
        node_names,
        cell_names,
    ]


def calculate_similarity_weights(
    correlations,
    min_correlation=DEFAULT_MIN_CORRELATION,
    temperature=DEFAULT_TEMPERATURE,
):
    """
    Convert correlations into normalized cell-line weights.
    """

    if temperature <= 0:
        raise ValueError(
            "Temperature must be greater than zero."
        )

    correlations = correlations.fillna(-np.inf)

    eligible = correlations >= min_correlation

    clipped = correlations.clip(
        lower=min_correlation
    )

    scaled = clipped / temperature

    row_max = scaled.replace(
        -np.inf,
        np.nan,
    ).max(axis=1)

    exponentials = np.exp(
        scaled.sub(row_max, axis=0)
    )

    exponentials = exponentials.where(
        eligible,
        0.0,
    )

    row_sums = exponentials.sum(axis=1)

    return exponentials.div(
        row_sums.replace(0.0, np.nan),
        axis=0,
    ).fillna(0.0)


def compute_node_drug_sensitivity(
    correlations,
    drug_sensitivity,
    min_correlation=DEFAULT_MIN_CORRELATION,
    temperature=DEFAULT_TEMPERATURE,
):
    """
    Calculate predicted sensitivity for each drug and bubble.

    Returns:
        DataFrame with drugs as rows and bubbles as columns.
    """

    weights = calculate_similarity_weights(
        correlations,
        min_correlation=min_correlation,
        temperature=temperature,
    )

    scores = pd.DataFrame(
        index=drug_sensitivity.index,
        columns=correlations.index,
        dtype=float,
    )

    for drug in drug_sensitivity.index:
        drug_values = drug_sensitivity.loc[drug].dropna()

        valid_cells = [
            cell
            for cell in drug_values.index
            if cell in weights.columns
        ]

        if not valid_cells:
            continue

        valid_weights = weights[valid_cells]

        weight_totals = valid_weights.sum(axis=1)

        normalized_weights = valid_weights.div(
            weight_totals.replace(0.0, np.nan),
            axis=0,
        ).fillna(0.0)

        scores.loc[drug] = normalized_weights.dot(
            drug_values[valid_cells]
        )

    return scores


def run_pharmacogenomic_pipeline(
    node_centroid_file,
    bulk_expression_file,
    drug_sensitivity_file,
    output_directory="output/pharmacogenomics",
    min_correlation=DEFAULT_MIN_CORRELATION,
    temperature=DEFAULT_TEMPERATURE,
):
    """Run the complete pharmacogenomic scoring workflow."""

    output_directory = Path(output_directory)
    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("Loading bubble-node centroid expression...")
    node_expression = load_node_expression(
        node_centroid_file
    )

    print("Loading bulk cell-line expression...")
    bulk_expression = load_expression_matrix(
        bulk_expression_file
    )

    print("Loading drug-sensitivity matrix...")
    drug_sensitivity = load_drug_sensitivity_matrix(
        drug_sensitivity_file
    )

    print("Aligning genes and cell lines...")

    (
        node_aligned,
        bulk_aligned,
        sensitivity_aligned,
    ) = align_inputs(
        node_expression,
        bulk_expression,
        drug_sensitivity,
    )

    print(f"Common genes: {node_aligned.shape[0]}")
    print(f"Bubble nodes: {node_aligned.shape[1]}")
    print(f"Shared cell lines: {bulk_aligned.shape[1]}")
    print(f"Drugs: {sensitivity_aligned.shape[0]}")

    print("Calculating node-to-cell-line correlations...")

    correlations = calculate_correlations(
        node_aligned,
        bulk_aligned,
    )

    print("Calculating predicted drug sensitivity...")

    predicted_scores = compute_node_drug_sensitivity(
        correlations=correlations,
        drug_sensitivity=sensitivity_aligned,
        min_correlation=min_correlation,
        temperature=temperature,
    )

    node_aligned.to_csv(
        output_directory / "sc_node_expr_aligned.csv"
    )

    bulk_aligned.to_csv(
        output_directory / "bulk_cell_expr_aligned.csv"
    )

    sensitivity_aligned.to_csv(
        output_directory / "bulk_drug_sens_aligned.csv"
    )

    correlations.to_csv(
        output_directory
        / "node_cell_line_correlations.csv"
    )

    predicted_scores.to_csv(
        output_directory
        / "predicted_node_drug_sensitivity.csv"
    )

    print("\nPharmacogenomic scoring complete.")
    print(
        "Saved:",
        output_directory
        / "predicted_node_drug_sensitivity.csv",
    )

    return predicted_scores


def main():
    """Command-line entry point."""

    parser = argparse.ArgumentParser(
        description=(
            "Calculate synthetic drug-sensitivity scores "
            "for scBubbleTree nodes."
        )
    )

    parser.add_argument(
        "--nodes",
        required=True,
        help="Bubble centroid CSV file.",
    )

    parser.add_argument(
        "--bulk-expression",
        required=True,
        help="Bulk cell-line expression CSV file.",
    )

    parser.add_argument(
        "--drug-sensitivity",
        required=True,
        help="Bulk drug-sensitivity CSV file.",
    )

    parser.add_argument(
        "--output",
        default="output/pharmacogenomics",
        help="Output directory.",
    )

    parser.add_argument(
        "--min-correlation",
        type=float,
        default=DEFAULT_MIN_CORRELATION,
        help="Minimum correlation for cell-line weighting.",
    )

    parser.add_argument(
        "--temperature",
        type=float,
        default=DEFAULT_TEMPERATURE,
        help="Softmax temperature.",
    )

    args = parser.parse_args()

    run_pharmacogenomic_pipeline(
        node_centroid_file=args.nodes,
        bulk_expression_file=args.bulk_expression,
        drug_sensitivity_file=args.drug_sensitivity,
        output_directory=args.output,
        min_correlation=args.min_correlation,
        temperature=args.temperature,
    )


if __name__ == "__main__":
    main()