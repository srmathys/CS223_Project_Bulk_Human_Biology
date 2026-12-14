# Author: Anjali Chauhan
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Function-based Claude-driven scRNA-seq QC pipeline


# ---------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------

import contextlib
import gc
import io
import os
import traceback
from dataclasses import dataclass
from pathlib import Path

import anndata as ad
import anthropic
import numpy as np
import scanpy as sc
from dotenv import load_dotenv


# ---------------------------------------------------------------------
# Claude tool definition
# ---------------------------------------------------------------------

RUN_PYTHON_TOOL = {
    "name": "run_python",
    "description": (
        "Execute Python code locally in a persistent namespace. "
        "Use this to load, inspect, QC-filter, and save AnnData files."
    ),
    "input_schema": {
        "type": "object",
        "properties": {
            "code": {
                "type": "string",
                "description": "Python code to execute locally.",
            }
        },
        "required": ["code"],
        "additionalProperties": False,
    },
    "strict": True,
}


# ---------------------------------------------------------------------
# Claude system instructions
# ---------------------------------------------------------------------

SYSTEM_PROMPT = """
You are an expert bioinformatician specializing in Scanpy and scRNA-seq.

Use the run_python tool to execute the QC workflow locally. Do not merely
write code for the user to run later.

This stage performs QC only. Do not calculate marker genes.

First determine whether the dataset has already undergone QC. Evidence
of previous QC includes existing observation columns such as:

- nCount_RNA
- nFeature_RNA
- percent.mt
- percent.rp
- n_genes_by_counts
- n_cells_by_counts
- total_counts
- pct_dropout_by_counts

Additional evidence includes existing PCA, Harmony, UMAP, Leiden,
cell_type, final_anno, or final_leuk_anno results.

If the dataset has already undergone QC:

- Do not rerun cell filtering.
- Do not rerun gene filtering.
- Do not recalculate QC metrics that already exist.
- Do not normalize or apply log1p again.
- Preserve the existing cell and gene dimensions.
- Reuse existing QC metadata and embeddings.
- Do not create unnecessary duplicate expression matrices.

If the dataset has not undergone QC:

- Calculate missing QC metrics using sparse-compatible methods.
- Apply the requested QC thresholds.
- Normalize and log-transform only if genuine raw counts exist.

Important memory rules:

- Never convert a large sparse matrix to a dense array.
- Do not call adata.raw.to_adata().
- Do not create unnecessary full-size copies of AnnData.
- Do not calculate marker genes during this stage.
- Save the processed AnnData file before finishing.
- Never print full PCA arrays, neighbor dictionaries, or large objects.

The input and output paths are available in the Python namespace.
"""


# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------

@dataclass
class PipelineConfig:
    """
    Store all configuration values needed by the QC pipeline.
    """

    project_dir: Path
    data_dir: Path
    output_dir: Path
    model: str
    max_tokens: int
    max_iterations: int
    test_mode: bool
    skip_existing: bool


def build_config():
    """
    Load environment variables and create the pipeline configuration.
    """

    # Load the API key and other settings from .env.
    load_dotenv()

    # Require the API key, but never store it directly in this script.
    if not os.getenv("ANTHROPIC_API_KEY"):
        raise RuntimeError(
            "ANTHROPIC_API_KEY was not found in .env."
        )

    project_dir = Path(__file__).resolve().parent

    config = PipelineConfig(
        project_dir=project_dir,
        data_dir=project_dir / "data",
        output_dir=project_dir / "output/processed",
        model=os.getenv(
            "ANTHROPIC_MODEL",
            "claude-sonnet-5",
        ),
        max_tokens=4096,
        max_iterations=8,
        test_mode=os.getenv(
            "TEST_MODE",
            "false",
        ).lower() == "true",
        skip_existing=os.getenv(
            "SKIP_EXISTING",
            "false",
        ).lower() == "true",
    )

    # Make sure the output directory exists.
    config.output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    return config


def discover_input_files(config):
    """
    Find and validate the expected input AnnData files.
    """

    input_files = sorted(
        config.data_dir.glob("*.h5ad")
    )

    if len(input_files) != 4:
        raise RuntimeError(
            f"Expected 4 input .h5ad files, "
            f"found {len(input_files)}."
        )

    return input_files


def select_input_files(config, all_input_files):
    """
    Select either one test dataset or all four datasets.
    """

    if config.test_mode:
        test_file = (
            config.data_dir
            / "human_bone_marrow_hematopoieticd.h5ad"
        )

        if not test_file.exists():
            raise FileNotFoundError(
                f"Test dataset was not found: {test_file}"
            )

        return [test_file]

    return all_input_files


# ---------------------------------------------------------------------
# Local Python execution
# ---------------------------------------------------------------------

def run_python(code, namespace):
    """
    Execute Claude's Python code and capture its output.
    """

    buffer = io.StringIO()

    try:
        with contextlib.redirect_stdout(buffer), contextlib.redirect_stderr(
            buffer
        ):
            exec(code, namespace)

    except BaseException:
        # Return the full traceback to Claude for debugging.
        buffer.write(traceback.format_exc())

    return buffer.getvalue() or "(no output)"


# ---------------------------------------------------------------------
# Processing-state detection
# ---------------------------------------------------------------------

def looks_already_processed(adata):
    """
    Detect whether an AnnData object already appears to be processed.
    """

    qc_columns = {
        "nCount_RNA",
        "nFeature_RNA",
        "percent.mt",
        "percent.rp",
        "n_genes_by_counts",
        "n_cells_by_counts",
        "total_counts",
        "pct_dropout_by_counts",
    }

    annotation_columns = {
        "cell_type",
        "final_anno",
        "final_leuk_anno",
        "leiden",
    }

    embedding_exists = any(
        key in adata.obsm
        for key in [
            "X_pca",
            "X_harmony",
            "X_umap",
        ]
    )

    qc_column_count = len(
        qc_columns.intersection(adata.obs.columns)
    )

    annotation_exists = bool(
        annotation_columns.intersection(adata.obs.columns)
    )

    return embedding_exists and (
        qc_column_count >= 2 or annotation_exists
    )


# ---------------------------------------------------------------------
# AnnData saving
# ---------------------------------------------------------------------

def compact_and_save(namespace, output_file):
    """
    Save AnnData with compression.

    For datasets already containing normalized data, duplicate layers
    and duplicate raw matrices are removed when safe.
    """

    adata = namespace.get("adata")

    if adata is None:
        return False

    if looks_already_processed(adata):

        # Remove unnecessary duplicate expression layers.
        for layer_name in list(adata.layers.keys()):
            del adata.layers[layer_name]

        # Remove raw if it duplicates adata.X.
        adata.raw = None

    # Save using gzip compression.
    adata.write_h5ad(
        output_file,
        compression="gzip",
        compression_opts=4,
    )

    return output_file.exists()


# ---------------------------------------------------------------------
# One-dataset QC workflow
# ---------------------------------------------------------------------

def process_one_dataset(input_file, config, client):
    """
    Run the Claude QC workflow for one input dataset.
    """

    stem = input_file.stem

    output_file = (
        config.output_dir
        / f"{stem}_processed.h5ad"
    )

    report_file = (
        config.output_dir
        / f"{stem}_qc_explanation.txt"
    )

    # Avoid repeating work when requested.
    if config.skip_existing and output_file.exists():
        print(f"Skipping existing output: {output_file}")
        return output_file

    # Claude uses this namespace across tool calls for this dataset.
    namespace = {
        "__name__": "__agent__",
        "INPUT_FILE": str(input_file),
        "OUTPUT_FILE": str(output_file),
        "REPORT_FILE": str(report_file),
        "OUTPUT_DIR": str(config.output_dir),
        "ad": ad,
        "sc": sc,
        "np": np,
    }

    task = f"""
Use the run_python tool to perform QC on this local AnnData file:

Input:
{input_file}

Save the processed AnnData object to:

{output_file}

Perform the following workflow:

1. Load the file using scanpy.read_h5ad.
2. Inspect summaries of adata.X, adata.raw, adata.layers,
   adata.obs, adata.var, adata.uns, and adata.obsm.
3. Determine whether the data contain raw counts,
   normalized/log-transformed values, or scaled values.
4. Determine whether QC has already been completed.
5. Report the processing state before making changes.
6. Check whether adata.X is sparse.
7. Detect mitochondrial genes using MT- or mt- prefixes.
8. Detect ribosomal genes using RPS or RPL prefixes.
9. Detect hemoglobin genes using HB, HBA, or HBB prefixes.
10. Reuse existing QC columns when available.

If QC was already completed:

11. Do not rerun cell filtering.
12. Do not rerun gene filtering.
13. Do not recalculate existing QC metrics.
14. Do not normalize or apply log1p again.
15. Preserve the existing dimensions.

If QC was not completed:

16. Calculate missing QC metrics sparsely.
17. Filter cells with fewer than 100 detected genes.
18. Filter genes detected in fewer than 3 cells when reliable
    count-like data are available.
19. Filter cells with mitochondrial percentage >= 10 percent.
20. Normalize and log-transform only genuine raw counts.

For all datasets:

21. Never convert a large sparse matrix to dense format.
22. Do not call adata.raw.to_adata().
23. Do not calculate marker genes.
24. Ensure that running  type(adata.X) does not read out as None
25. Preserve existing embeddings and annotations when appropriate.
26. Save the AnnData object to exactly:

    {output_file}

27. Verify that the output file exists and report its size.

Save the AnnData file before providing a lengthy explanation.

At the end, explain:

- whether QC was already completed;
- the expression state;
- QC columns reused or calculated;
- whether filtering was skipped or performed;
- final dimensions;
- final output path.

Keep all output concise.
"""

    messages = [
        {
            "role": "user",
            "content": task,
        }
    ]

    final_text = "No final explanation was returned."

    for iteration in range(
        1,
        config.max_iterations + 1,
    ):
        response = client.messages.create(
            model=config.model,
            max_tokens=config.max_tokens,
            system=SYSTEM_PROMPT,
            tools=[RUN_PYTHON_TOOL],
            messages=messages,
        )

        messages.append(
            {
                "role": "assistant",
                "content": response.content,
            }
        )

        tool_blocks = [
            block
            for block in response.content
            if block.type == "tool_use"
        ]

        # Tool results must immediately follow Claude's tool-use message.
        if tool_blocks:
            tool_results = []

            for block in tool_blocks:
                code = block.input.get("code", "")

                print(
                    f"\n--- {input_file.name}: "
                    f"Claude iteration {iteration} ---"
                )
                print(code)

                observation = run_python(
                    code,
                    namespace,
                )

                print("--- Local result ---")
                print(observation)

                tool_results.append(
                    {
                        "type": "tool_result",
                        "tool_use_id": block.id,
                        "content": observation,
                    }
                )

            messages.append(
                {
                    "role": "user",
                    "content": tool_results,
                }
            )

            continue

        if response.stop_reason == "refusal":
            final_text = (
                "Claude refused to complete this dataset."
            )
            break

        if response.stop_reason == "max_tokens":
            messages.append(
                {
                    "role": "user",
                    "content": (
                        "Continue concisely. Prioritize saving "
                        "and verifying the output file."
                    ),
                }
            )
            continue

        final_text = "\n".join(
            block.text
            for block in response.content
            if hasattr(block, "text")
        )
        break

    # Save the processed AnnData object.
    compact_and_save(
        namespace,
        output_file,
    )

    # Save Claude's explanation.
    report_file.write_text(
        final_text,
        encoding="utf-8",
    )

    print(f"\n--- Finished: {input_file.name} ---")
    print(final_text)
    print(f"Processed file exists: {output_file.exists()}")
    print(f"Report file exists: {report_file.exists()}")

    # Release memory before processing the next dataset.
    del namespace
    gc.collect()

    return output_file


# ---------------------------------------------------------------------
# Complete QC pipeline
# ---------------------------------------------------------------------

def run_qc_pipeline():
    """
    Run the complete QC stage for the selected datasets.

    This is the function that a future main.py file will call.
    """

    config = build_config()

    # Create the Anthropic client only when the pipeline runs.
    client = anthropic.Anthropic()

    all_input_files = discover_input_files(config)
    input_files = select_input_files(
        config,
        all_input_files,
    )

    print(f"Processing {len(input_files)} dataset(s).")

    output_files = []

    for input_file in input_files:
        output_file = process_one_dataset(
            input_file,
            config,
            client,
        )
        output_files.append(output_file)

    print("\nQC processing complete.")

    return output_files


# ---------------------------------------------------------------------
# Direct execution
# ---------------------------------------------------------------------

# This allows the file to be imported by main.py without automatically
# running the QC pipeline.
if __name__ == "__main__":
    run_qc_pipeline()
