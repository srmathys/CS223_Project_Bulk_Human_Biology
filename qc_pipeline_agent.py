import contextlib
import gc
import io
import os
import traceback
from pathlib import Path

import anndata as ad
import anthropic
import numpy as np
import scanpy as sc
from dotenv import load_dotenv


load_dotenv()

if not os.getenv("ANTHROPIC_API_KEY"):
    raise RuntimeError("ANTHROPIC_API_KEY was not found in .env.")


PROJECT_DIR = Path(__file__).resolve().parent
DATA_DIR = PROJECT_DIR / "data"
OUTPUT_DIR = PROJECT_DIR / "output"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

ALL_INPUT_FILES = sorted(DATA_DIR.glob("*.h5ad"))

if len(ALL_INPUT_FILES) != 4:
    raise RuntimeError(
        f"Expected 4 input .h5ad files, found {len(ALL_INPUT_FILES)}."
    )

TEST_MODE = os.getenv("TEST_MODE", "false").lower() == "true"
SKIP_EXISTING = os.getenv("SKIP_EXISTING", "false").lower() == "true"

if TEST_MODE:
    INPUT_FILES = [
        DATA_DIR / "human_bone_marrow_hematopoieticd.h5ad"
    ]
else:
    INPUT_FILES = ALL_INPUT_FILES


MODEL = os.getenv("ANTHROPIC_MODEL", "claude-sonnet-5")
MAX_TOKENS = 4096
MAX_ITERATIONS = 8

client = anthropic.Anthropic()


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


SYSTEM_PROMPT = """
You are an expert bioinformatician specializing in Scanpy and scRNA-seq.

Use the run_python tool to execute the QC workflow locally. Do not merely
write code for the user to run later.

This stage performs QC only. Do not calculate marker genes.

For each dataset, complete the main workflow in one or two tool calls.
Save the processed AnnData file before writing a lengthy explanation.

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
- Do not create a counts layer unless genuine raw integer counts exist.
- Do not preserve adata.raw if it duplicates the normalized matrix
  in adata.X.
- Keep only one primary sparse expression representation when possible.

If the dataset has not undergone QC:

- Calculate missing QC metrics using sparse-compatible methods.
- Apply the requested QC thresholds.
- Normalize and log-transform only if genuine raw counts exist.

Important memory rules:

- Never convert a large sparse matrix to dense format.
- Do not call adata.raw.to_adata().
- Do not create unnecessary full-size copies of AnnData.
- Do not calculate marker genes during this stage.
- Save the processed AnnData file before finishing.
- When inspecting adata.uns, print only keys and shapes.
- Never print full PCA arrays, neighbor dictionaries, or large numerical
  objects.

The paths INPUT_FILE, OUTPUT_FILE, and REPORT_FILE are already available
in the Python namespace.
"""


def run_python(code, namespace):
    """Execute Claude's code and capture its output."""
    buffer = io.StringIO()

    try:
        with contextlib.redirect_stdout(buffer), contextlib.redirect_stderr(
            buffer
        ):
            exec(code, namespace)

    except BaseException:
        buffer.write(traceback.format_exc())

    return buffer.getvalue() or "(no output)"


def looks_already_processed(adata):
    """Detect evidence that QC and preprocessing already occurred."""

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
        for key in ["X_pca", "X_harmony", "X_umap"]
    )

    qc_column_count = len(qc_columns.intersection(adata.obs.columns))
    annotation_exists = bool(
        annotation_columns.intersection(adata.obs.columns)
    )

    return embedding_exists and (
        qc_column_count >= 2 or annotation_exists
    )


def compact_and_save(namespace, output_file):
    """
    Save AnnData with compression and avoid duplicate full-size matrices
    for datasets that were already processed.
    """
    adata = namespace.get("adata")

    if adata is None:
        return False

    if looks_already_processed(adata):
        for layer_name in list(adata.layers.keys()):
            del adata.layers[layer_name]

        adata.raw = None

    adata.write_h5ad(
        output_file,
        compression="gzip",
        compression_opts=4,
    )

    return output_file.exists()


def process_one_dataset(input_file):
    """Run QC for one input dataset."""

    stem = input_file.stem

    output_file = OUTPUT_DIR / f"{stem}_processed.h5ad"
    report_file = OUTPUT_DIR / f"{stem}_qc_explanation.txt"

    if SKIP_EXISTING and output_file.exists():
        print(f"Skipping existing output: {output_file}")
        return

    namespace = {
        "__name__": "__agent__",
        "INPUT_FILE": str(input_file),
        "OUTPUT_FILE": str(output_file),
        "REPORT_FILE": str(report_file),
        "OUTPUT_DIR": str(OUTPUT_DIR),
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
2. Inspect only summaries of adata.X, adata.raw, adata.layers,
   adata.obs, adata.var, adata.uns, and adata.obsm.
3. Determine whether the dataset contains raw counts,
   normalized/log-transformed values, or scaled values.
4. Determine whether the dataset has already undergone QC.
5. Report the processing state before making changes.
6. Check whether adata.X is sparse.
7. Detect mitochondrial genes using MT- or mt- prefixes.
8. Detect ribosomal genes using RPS or RPL prefixes.
9. Detect hemoglobin genes using HB, HBA, or HBB prefixes.
10. Reuse existing QC columns when available, including:
    nCount_RNA, nFeature_RNA, percent.mt, percent.rp,
    n_genes_by_counts, n_cells_by_counts, and total_counts.

If existing QC metadata, embeddings, Leiden labels, or cell annotations
show that QC was already completed:

11. Do not rerun cell filtering.
12. Do not rerun gene filtering.
13. Do not recalculate existing QC metrics.
14. Do not normalize or apply log1p again.
15. Preserve the existing cell and gene dimensions.

If the dataset has not undergone QC:

16. Calculate only missing QC metrics using sparse-compatible methods.
17. Filter cells with fewer than 100 detected genes.
18. Filter genes detected in fewer than 3 cells only when reliable
    count-like data are available.
19. Filter cells with mitochondrial percentage greater than or equal
    to 10 percent.
20. Normalize and log-transform only if genuine raw counts exist.

For all datasets:

21. Never convert the full sparse matrix to a dense array.
22. Do not call adata.raw.to_adata().
23. Do not calculate marker genes yet.
24. Preserve existing PCA, Harmony, UMAP, Leiden, and annotation results.
25. Avoid creating duplicate expression matrices.
26. Save the processed AnnData object to exactly:

    {output_file}

27. Verify that the output file exists and report its size.

Save the AnnData file before providing a lengthy explanation.

At the end, explain:

- whether QC had already been completed;
- the detected expression state;
- the QC columns reused or calculated;
- whether filtering was skipped or performed;
- the number of cells and genes remaining;
- the final output path.

Keep all printed output concise.
"""

    messages = [{"role": "user", "content": task}]
    final_text = "No final explanation was returned."

    for iteration in range(1, MAX_ITERATIONS + 1):
        response = client.messages.create(
            model=MODEL,
            max_tokens=MAX_TOKENS,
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

                observation = run_python(code, namespace)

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

            if response.stop_reason == "max_tokens":
                print(
                    f"Iteration {iteration} reached the token limit "
                    "after requesting tool execution."
                )

            continue

        if response.stop_reason == "refusal":
            final_text = "Claude refused to complete this dataset."
            break

        if response.stop_reason == "max_tokens":
            messages.append(
                {
                    "role": "user",
                    "content": (
                        "Continue the workflow concisely. Prioritize saving "
                        "and verifying the output file."
                    ),
                }
            )
            continue

        if response.stop_reason != "tool_use":
            final_text = "\n".join(
                block.text
                for block in response.content
                if hasattr(block, "text")
            )
            break

    compact_and_save(namespace, output_file)

    report_file.write_text(final_text, encoding="utf-8")

    print(f"\n--- Finished: {input_file.name} ---")
    print(final_text)
    print(f"Processed file exists: {output_file.exists()}")
    print(f"Report file exists: {report_file.exists()}")

    del namespace
    gc.collect()


print(f"Processing {len(INPUT_FILES)} dataset(s).")

for input_file in INPUT_FILES:
    process_one_dataset(input_file)

print("\nQC processing complete.")