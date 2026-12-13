# Authors: Anjali Chauhan, Carly Hilvert, Sharon Mathys
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Main project pipeline orchestrator

# ---------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------

import argparse
import os


# ---------------------------------------------------------------------
# Pipeline-stage functions
# ---------------------------------------------------------------------

def run_qc_stage(skip_existing=False):
    """
    Run the Claude-driven QC stage.
    """

    # The QC module reads this environment variable.
    os.environ["SKIP_EXISTING"] = str(
        skip_existing
    ).lower()

    from qc_pipeline_functions import (
        run_qc_pipeline,
    )

    return run_qc_pipeline()


def run_pca_stage():
    """
    Run the standardized HVG and PCA stage.
    """

    from pca_pipeline_functions import (
        run_pca_pipeline,
    )

    return run_pca_pipeline()


def run_marker_stage():
    """
    Run the preliminary marker-gene stage.
    """

    from marker_pipeline_functions import (
        run_marker_pipeline,
    )

    return run_marker_pipeline()


# ---------------------------------------------------------------------
# Command-line interface
# ---------------------------------------------------------------------

def parse_arguments():
    """
    Define command-line options for selecting pipeline stages.
    """

    parser = argparse.ArgumentParser(
        description=(
            "Run stages of the CS223 scRNA-seq pipeline."
        )
    )

    parser.add_argument(
        "--stage",
        choices=[
            "qc",
            "pca",
            "markers",
            "all",
        ],
        default="all",
        help=(
            "Pipeline stage to run. "
            "Default: all."
        ),
    )

    parser.add_argument(
        "--skip-existing",
        action="store_true",
        help=(
            "Skip QC outputs that already exist."
        ),
    )

    return parser.parse_args()


# ---------------------------------------------------------------------
# Main pipeline function
# ---------------------------------------------------------------------

def run_pipeline(stage, skip_existing=False):
    """
    Run the selected pipeline stage.

    Stages are ordered as:

    QC -> PCA/HVG -> markers

    The order matters because the PCA and marker stages use outputs
    created by earlier stages.
    """

    results = {}

    if stage in {"qc", "all"}:
        print("\n=== Starting QC stage ===")

        results["qc"] = run_qc_stage(
            skip_existing=skip_existing
        )

        print("=== QC stage complete ===")

    if stage in {"pca", "all"}:
        print("\n=== Starting PCA/HVG stage ===")

        results["pca"] = run_pca_stage()

        print("=== PCA/HVG stage complete ===")

    if stage in {"markers", "all"}:
        print("\n=== Starting marker stage ===")

        results["markers"] = run_marker_stage()

        print("=== Marker stage complete ===")

    return results


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

if __name__ == "__main__":
    arguments = parse_arguments()

    run_pipeline(
        stage=arguments.stage,
        skip_existing=arguments.skip_existing,
    )