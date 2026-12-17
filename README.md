# CS223: Making Bulk Human Biology Computable

## Project overview

This project creates a computational pipeline for analyzing large single-cell RNA-sequencing datasets and connecting cell-state structure to predicted drug sensitivity.

The pipeline can:

1. Process single-cell AnnData files with quality control.
2. Calculate highly variable genes and PCA representations.
3. Generate scBubbleTree cell clusters.
4. Convert bubble-tree outputs into NetworkX graphs.
5. Calculate or retrieve drug-sensitivity information.
6. Create and test drug-response models.
7. Visualize predicted treatment effects using Plotly.

## Authors

- Anjali Chauhan
- Carly Hilvert
- Sharon Mathys

## Software requirements

### Claude

This pipeline utilizes Claude with Sonnet-5. You must install a working .env file with your own Anthropic API Key prior to analysis.

### Python

The project was developed using Python 3.14. The Python version should match the project environment because several scientific packages may depend on specific Python versions.

Required Python packages include:

```text
anndata
anthropic
chembl_webresource_client
leidenalg==0.12.0
matplotlib
networkx
numpy
pandas
plotly
python-dotenv
python-igraph
rdkit
requests
rpy2
scanpy
scikit-learn
scipy
```

Additional packages may be required by individual project modules, including `scipy`, `scikit-learn`, and `streamlit` if the interactive visualization application is used.

### R

The R installation must include:

```text
leiden
scBubbletree
Seurat
```

`rpy2` is used to connect the Python pipeline to R-based scBubbleTree functions.

## Expected project structure

```text
project_directory/
├── data/
│   └── input .h5ad files
├── bulk_expression/
│   └── GDSC bulk-expression input file
├── output/
│   ├── processed/
│   ├── scbt/
│   ├── networkx/
│   ├── models/
│   │   ├── drug_info/
│   │   ├── training_matrix/
│   │   └── scoring/
│   └── predictions/
├── main.py
├── qc_pipeline_functions.py
├── pca_pipeline_functions.py
├── marker_pipeline_functions.py
├── py2r_scbt.py
├── scbt2nx.py
├── GDSC_drug_sensitivity_score.py
├── pred_modeling.py
└── drug_sensitivity_plotly.py
```

The `data/` directory contains the input AnnData files. Generated results should be written to `output/` and its subdirectories.
## Bulk-expression input

The `bulk_expression/` directory must contain the GDSC bulk-expression file required for drug scoring and model creation.

The main pipeline creates this directory if necessary, but the GDSC input file must be placed there before running the drug-scoring or model stages.
## Main pipeline entry point

The complete pipeline is controlled through `main.py`.

```bash
python main.py
```

The default stage is `all`, which runs the primary preprocessing, bubble-tree, and graph-generation stages. Model creation is optional and is enabled with `--create_model`.

## Available pipeline stages

### Quality control

```bash
python main.py --stage qc
```

This stage calls `qc_pipeline_functions.run_qc_pipeline()`. It processes input files, checks whether previous QC has already been performed, avoids unnecessary duplicate processing, and saves the processed AnnData results.

To skip QC outputs that already exist:

```bash
python main.py --stage qc --skip-existing
```

### PCA and highly variable genes

```bash
python main.py --stage pca
```

This stage calls `pca_pipeline_functions.run_pca_pipeline()`. It prepares the expression matrix, selects highly variable genes, recalculates PCA, and stores PCA information for downstream bubble-tree analysis.

### scBubbleTree generation

```bash
python main.py --stage bubbletree
```

This stage calls `py2r_scbt.scbt()` for each input file and uses the Python-to-R bridge to generate scBubbleTree results.

### NetworkX graph generation

```bash
python main.py --stage graph
```

This stage calls `scbt2nx.scbt_to_nx()` and converts scBubbleTree structures into NetworkX graphs for downstream structural and pharmacogenomic analysis.

### Model creation

```bash
python main.py --stage model
```

To create the model as part of the full pipeline:

```bash
python main.py --stage all --create_model
```

The model stage uses the requested model drugs. The default drugs are:

```text
Erlotinib
Temozolomide
Palbociclib
```

Custom drugs can be supplied with:

```bash
python main.py --stage model --model_drugs Erlotinib Temozolomide
```

### Drug-response visualization

```bash
python main.py \
    --stage drug_response \
    --treated_sample path/to/treated_sample.h5ad \
    --drug Erlotinib \
    --concentrations 0.1 1.0 10.0 25.0 50.0
```

This stage calls the treatment-model functions in `pred_modeling.py` and sends the resulting treated graph to `drug_sensitivity_plotly.generate_drug_sensitivity_plotly()`.

## Full preprocessing and graph workflow

The intended order for the main analysis is:

```text
input AnnData files
        ↓
quality control
        ↓
HVG and PCA preparation
        ↓
scBubbleTree generation
        ↓
NetworkX graph conversion
        ↓
drug scoring and modeling
        ↓
drug-response visualization
```

The QC, PCA, and marker stages communicate through saved files rather than keeping all AnnData objects in memory at the same time. This reduces memory pressure when processing hundreds of thousands of cells.

## Command-line options

The main command supports these arguments:

```text
--stage
--skip-existing
--create_model
--model_drugs
--treated_sample
--drug
--concentrations
```

Examples:

```bash
python main.py --stage qc --skip-existing
python main.py --stage pca
python main.py --stage bubbletree
python main.py --stage graph
python main.py --stage all
python main.py --stage all --create_model
```

## Memory considerations

The input datasets contain hundreds of thousands of cells and tens of thousands of genes. The pipeline should therefore be run sequentially rather than loading all datasets into memory simultaneously.

Recommended practices:

- Process one dataset at a time.
- Preserve sparse expression matrices.
- Avoid converting full expression matrices to dense arrays.
- Use `--skip-existing` when rerunning QC.
- Verify available disk space before generating additional copies.
- Run model creation separately when memory is limited.

## Error handling

The graphing, drug-scoring, model, and visualization stages include exception handling so that errors are printed with the relevant stage name. A failed stage should be investigated before relying on downstream outputs.

Before running the complete pipeline, check that:

- input `.h5ad` files are present in `data/`
- required Python and R packages are installed
- `rpy2` can locate the R installation
- scBubbleTree is installed in R
- output directories are writable
- sufficient memory and disk space are available

## Github Repo
https://github.com/srmathys/CS223_Project_Bulk_Human_Biology
