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
import sys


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

def run_graph_stage(files):
    # Runs the scbubbletree creation and gene creations
    from py2r_scbt import scbt
    from scbt2nx import scbt_to_nx
    # takes entries in file names. Can be single or list
    for file in files:
        try:
            scbt(file)
        except:
            print(f"scBubbleTree creation failed for {file.stem}")
        try:
            scbt_to_nx(file)
        except:
            print(f"NetworkX graph creation failed for {file.stem}")
    return

def run_model_creation(create_model=True, drugs, test = False ):
    from pred_modeling import create_model
    modeling(create_model, drugs, test)
    return

def run_treatment_model():
    #from pred_modeling import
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
            "drug_response"
        ],
        default="all",
        help=(
            "Pipeline stage to run. "
            "Default: all."
            "drug_response shifts to visualization mode"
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
        "--model_drugs",
        nargs = "+",
        default = ["Erlotinib", "Temozolomide", "Palbociclib"]
    )

    parser.add_argument(
        "--drug_info",
        nargs = 2,
        required = False,
        help=("Drug information: drug name conc"))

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

def run_pipeline(stage, skip_existing=False, create_model=True,
                 model_drugs = None, drug_info = False, treated_tree = False):
    """
    Run the selected pipeline stage.

    Stages are ordered as:

    QC -> PCA/HVG -> graph

    The order matters because the PCA and marker stages use outputs
    created by earlier stages.
    """
    # Using the default Data Folder (for SRM code blocks)
    DATA_FOLDER = Path("./data")
    # Creating a list of Path files to feed or loop through
    FILES = sorted(DATA_FOLDER.glob("*.h5ad"))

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
        # Ensuring that the Directories I need exist
        print("\n=== Confirming Directories ===")
        SCBT_PATH = Path("./output/scbt_data")
        SCBT_PATH.mkdir(
            parents=True,
            exist_ok=True,
        )
        NX_PATH = Path("./output/networkx")
        NX_PATH.mkdir(
            parents=True,
            exist_ok=True,
        )
        run_graph_stage(FILES)
        print("=== Graphing stage complete ===")

    if stage in {"modeling"}:
        print("\n=== Switching to treatment information Modeling Stage ===")
        if not drug_info:
            sys.exit("Please retry with the drug information entered as --drug_info name conc(in uM)")



    if create_model:
        print("\n=== Creating Model from Pipeline Stage ===")
        run_model_creation(create_model, model_drugs)

    if treated_tree:
        return



    return results


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

if __name__ == "__main__":
    arguments = parse_arguments()
    if arguments.treated_tree:
        treated_tree=arguments.treated_tree
    else:
        treated_tree= False

    if arguments.drug_info:
        drug_info = arguments.drug_info
    else:
        drug_info = False

    FILES = []

    #this should have all the options present here
    run_pipeline(
        stage=arguments.stage,
        skip_existing=arguments.skip_existing,
        create_model=arguments.create_model,
        model_drugs = arguments.model_drugs,
        drug_info=drug_info,
        treated_tree=treated_tree

    )
