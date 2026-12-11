"""
Author: Anjali Chauhan and Carly Hilvert
Class: CS223
Project: Making Bulk Human Biology Computable

Prepare GDSC bulk expression and drug-sensitivity matrices.

Outputs:
    output/pharmacogenomics/bulk_cell_expr.csv
    output/pharmacogenomics/bulk_drug_sens.csv
"""

from pathlib import Path
import argparse
import re

import pandas as pd


# ---------------------------------------------------------------------
# Utility functions
# ---------------------------------------------------------------------

def normalize_gene_names(names):
    """Standardize gene identifiers."""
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


def find_column(dataframe, possible_names, description):
    """Find a column using several possible naming conventions."""
    normalized = {
        str(column).strip().lower().replace(" ", "_"): column
        for column in dataframe.columns
    }

    for name in possible_names:
        key = name.lower().replace(" ", "_")
        if key in normalized:
            return normalized[key]

    raise ValueError(
        f"Could not find the {description} column.\n"
        f"Available columns include: {list(dataframe.columns)[:30]}"
    )


# ---------------------------------------------------------------------
# Expression preparation
# ---------------------------------------------------------------------

def prepare_bulk_expression(expression_file):
    """
    Read a GDSC expression matrix.

    Expected format:
        first column = gene identifier
        remaining columns = cell lines
    """

    expression_file = Path(expression_file)

    print(f"Reading bulk expression file: {expression_file}")

    if expression_file.suffix.lower() in {".xlsx", ".xls"}:
        expression = pd.read_excel(
            expression_file,
            index_col=0,
        )
    else:
        expression = pd.read_csv(
            expression_file,
            sep=None,
            engine="python",
            index_col=0,
        )

    expression.index = normalize_gene_names(expression.index)
    expression.columns = normalize_cell_names(expression.columns)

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

    print(
        f"Expression matrix: "
        f"{expression.shape[0]} genes x "
        f"{expression.shape[1]} cell lines"
    )

    return expression


# ---------------------------------------------------------------------
# Drug-sensitivity preparation
# ---------------------------------------------------------------------

def prepare_drug_sensitivity(
    sensitivity_file,
    sensitivity_measure="LN_IC50",
):
    """
    Read long-format GDSC drug-sensitivity data and convert it to:

        drugs x cell lines

    Common measurements include:
        LN_IC50
        IC50
        AUC
        Z_SCORE
    """

    sensitivity_file = Path(sensitivity_file)

    print(f"Reading drug-sensitivity file: {sensitivity_file}")

    if sensitivity_file.suffix.lower() in {".xlsx", ".xls"}:
        response = pd.read_excel(sensitivity_file)
    else:
        response = pd.read_csv(
            sensitivity_file,
            sep=None,
            engine="python",
        )

    drug_column = find_column(
        response,
        [
            "drug_name",
            "drug",
            "DRUG_NAME",
            "Drug Name",
            "compound_name",
        ],
        "drug name",
    )

    cell_column = find_column(
        response,
        [
            "cell_line",
            "cell_line_name",
            "CELL_LINE_NAME",
            "cosmic_id",
            "COSMIC_ID",
            "cell_id",
        ],
        "cell-line",
    )

    value_column = find_column(
        response,
        [
            sensitivity_measure,
            sensitivity_measure.lower(),
            "LN_IC50",
            "IC50",
            "AUC",
            "Z_SCORE",
        ],
        "drug-sensitivity value",
    )

    response = response[
        [
            drug_column,
            cell_column,
            value_column,
        ]
    ].copy()

    response.columns = [
        "drug",
        "cell_line",
        "sensitivity",
    ]

    response["drug"] = response["drug"].astype(str).str.strip()
    response["cell_line"] = normalize_cell_names(
        response["cell_line"]
    )

    response["sensitivity"] = pd.to_numeric(
        response["sensitivity"],
        errors="coerce",
    )

    response = response.dropna(
        subset=["drug", "cell_line", "sensitivity"]
    )

    # If multiple measurements exist for the same drug and cell line,
    # use their mean.
    sensitivity = response.pivot_table(
        index="drug",
        columns="cell_line",
        values="sensitivity",
        aggfunc="mean",
    )

    print(
        f"Drug-sensitivity matrix: "
        f"{sensitivity.shape[0]} drugs x "
        f"{sensitivity.shape[1]} cell lines"
    )

    return sensitivity


# ---------------------------------------------------------------------
# Main preparation function
# ---------------------------------------------------------------------

def prepare_bulk_inputs(
    expression_file,
    sensitivity_file,
    output_directory="output/pharmacogenomics",
    sensitivity_measure="LN_IC50",
):
    """
    Create standardized bulk expression and drug-sensitivity matrices.
    """

    output_directory = Path(output_directory)
    output_directory.mkdir(
        parents=True,
        exist_ok=True,
    )

    expression = prepare_bulk_expression(
        expression_file
    )

    sensitivity = prepare_drug_sensitivity(
        sensitivity_file,
        sensitivity_measure=sensitivity_measure,
    )

    expression.columns = normalize_cell_names(
        expression.columns
    )
    sensitivity.columns = normalize_cell_names(
        sensitivity.columns
    )

    common_cells = (
        expression.columns
        .intersection(sensitivity.columns)
    )

    if len(common_cells) == 0:
        raise ValueError(
            "No shared cell lines were found between the "
            "expression and sensitivity files."
        )

    expression = expression[common_cells]
    sensitivity = sensitivity[common_cells]

    expression = expression.dropna(
        axis=0,
        how="all",
    )

    sensitivity = sensitivity.dropna(
        axis=0,
        how="all",
    )

    expression_output = (
        output_directory / "bulk_cell_expr.csv"
    )

    sensitivity_output = (
        output_directory / "bulk_drug_sens.csv"
    )

    expression.to_csv(expression_output)
    sensitivity.to_csv(sensitivity_output)

    metadata = pd.DataFrame(
        {
            "quantity": [
                "genes",
                "cell_lines",
                "drugs",
                "sensitivity_measure",
            ],
            "value": [
                expression.shape[0],
                len(common_cells),
                sensitivity.shape[0],
                sensitivity_measure,
            ],
        }
    )

    metadata.to_csv(
        output_directory / "bulk_input_metadata.csv",
        index=False,
    )

    print("\nBulk input preparation complete.")
    print(f"Shared cell lines: {len(common_cells)}")
    print(f"Saved: {expression_output}")
    print(f"Saved: {sensitivity_output}")


# ---------------------------------------------------------------------
# Command-line entry point
# ---------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Prepare GDSC bulk expression and "
            "drug-sensitivity matrices."
        )
    )

    parser.add_argument(
        "--expression",
        required=True,
        help="Path to the GDSC expression file.",
    )

    parser.add_argument(
        "--sensitivity",
        required=True,
        help="Path to the GDSC drug-sensitivity file.",
    )

    parser.add_argument(
        "--measure",
        default="LN_IC50",
        help=(
            "Sensitivity column to use, such as "
            "LN_IC50, IC50, AUC, or Z_SCORE."
        ),
    )

    parser.add_argument(
        "--output",
        default="output/pharmacogenomics",
        help="Directory for standardized output files.",
    )

    args = parser.parse_args()

    prepare_bulk_inputs(
        expression_file=args.expression,
        sensitivity_file=args.sensitivity,
        output_directory=args.output,
        sensitivity_measure=args.measure,
    )


if __name__ == "__main__":
    main()
