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
from datetime import datetime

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

def run_model_creation(drugs, timestamp, create_model=True, test = False):
    from pred_modeling import create_model
    create_model(drugs, test)
    return

def run_treatment_model(File, Drug, timestamp):
    from pred_modeling import run_model, predict_to_graph

    # create_model( True, False, timestamp)
    prediction = run_model(File, Drug, timestamp)
    predict_to_graph(File, prediction, timestamp)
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
        action="store_true",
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
        help=("Drug information: drug name than concentration in uM"))

    parser.add_argument(
        "--treated_sample",
        type = str,
        required = False,
        help = ("The name of the sample set (without extension) to use for the treatment.")
    )

    return parser.parse_args()


# ---------------------------------------------------------------------
# Main pipeline function
# ---------------------------------------------------------------------

def run_pipeline(stage, model_drugs, skip_existing=False, create_model=True,
                 drug_info = False, treated_sample = False):
    """
    Run the selected pipeline stage.

    Stages are ordered as:

    QC -> PCA/HVG -> graph

    The order matters because the PCA and marker stages use outputs
    created by earlier stages.
    """
    # Using the default Data Folder (for SRM code blocks)
    # Setting this up for directory checks
    DATA_FOLDER = Path(__file__).parent/"data"
    PROCESSED_PATH = Path(__file__).parent/"output/processed"
    SCBT_PATH = Path(__file__).parent/"output/scbt"
    NX_PATH = Path(__file__).parent/"output/networkx"
    DRUG_INFO_PATH = Path(__file__).parent/"output/models/drug_info"
    TRAINING_PATH = Path(__file__).parent/"output/models/training_matrix"
    PREDICTIONS_PATH = Path(__file__).parent/"output/predictions"
    SCORING_PATH = Path(__file__).parent/"output/scoring"
    BULK_EXP_PATH = Path(__file__).parent/"bulk_expression"

    dirs = [DATA_FOLDER,PROCESSED_PATH,SCBT_PATH,NX_PATH,DRUG_INFO_PATH,
            TRAINING_PATH,PREDICTIONS_PATH,SCORING_PATH,BULK_EXP_PATH]

    timestamp = datetime.now().strftime("%Y%m%d-%H%M")
    # Creating a list of Path files to feed or loop through
    FILES = sorted(DATA_FOLDER.glob("*.h5ad"))

    results = {}

    if stage in {"qc", "all"}:
        print("\n=== Starting QC stage ===")
        # Making sure all the directories that we need exist
        PROCESSED_PATH.mkdir(
            parents=True,
            exist_ok=True,
        )
        # run the stage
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
        SCBT_PATH.mkdir(
            parents=True,
            exist_ok=True,
        )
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
        if not treated_sample:
            sys.exit("Please retry with the sample file name")
        run_treatment_model(treated_sample,drug_info)



    if create_model:
        print("\n=== Creating Model from Pipeline Stage ===")
        for d in dirs:
            if not d.is_dir():
                print(f"Creating directory {d}")
                d.mkdir(parents=True, exist_ok=True)

        run_model_creation(create_model, model_drugs, timestamp=timestamp)

    return results


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

if __name__ == "__main__":
    arguments = parse_arguments()
    if arguments.treated_sample:
        treated_sample=arguments.treated_sample
    else:
        treated_sample= False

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
        treated_sample=treated_sample
    )
