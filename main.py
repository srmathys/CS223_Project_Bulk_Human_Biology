# Authors: Anjali Chauhan, Carly Hilvert, Sharon Mathys
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Main project pipeline orchestrator

# ---------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------

import argparse
import os
from pathlib import Path
import py2r_scbt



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

def run_graph_stage():
    # Runs the scbubbletree creation and gene creations
    from py2r_scbt import (scbt,)
    # takes entries in bubbletree files
    return

def run_model_creation():
    return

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
            "graph",
            "all",
            "modeling"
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

    parser.add_argument(
        "--create_model",
        choices=[True, False],
        default = True,
        help=("Whether to create model from pipeline"))

    parser.add_argument(
        "--drug_info",
        nargs = 2,
        required = False,
        help=("Drug information"))

    parser.add_argument(
        "--treated_tree",
        type = str,
        required = False,
        help = ("The name of the file (without extension) to use for the treated tree.")
    )

    return parser.parse_args()


# ---------------------------------------------------------------------
# Main pipeline function
# ---------------------------------------------------------------------

def run_pipeline(stage, skip_existing=False, create_model=True, drug_name_conc=None):
    """
    Run the selected pipeline stage.

    Stages are ordered as:

    QC -> PCA/HVG -> graph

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

    if stage in {"graph", "all"}:
        #Modified by SRM
        print("\n=== Starting Bubble Tree Clusters and Graphing ===")
        scbt_data = Path("./output/scbt_data")
        scbt_data.mkdir(
            parents=True,
            exist_ok=True,
        )
        results["networxk"] = run_graph_stage()


        print("=== Graphing stage complete ===")
    #if stage in {"modeling"}:


    return results


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

if __name__ == "__main__":
    arguments = parse_arguments()

    FILES = []


    run_pipeline(
        stage=arguments.stage,
        skip_existing=arguments.skip_existing,
        create_model=arguments.create_model,

    )
