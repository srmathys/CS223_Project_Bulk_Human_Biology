# coding: utf-8
# Authors: Carly Hilvert and Leonard Wesley
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Drug sensitivity scoring
# This is the helper file to do the sensitivity scoring.
# Modified from provided code from Dr. Leonard Wesley

import networkx as nx
from scipy.stats import spearmanr
import pandas as pd
import requests
from chembl_webresource_client.new_client import new_client
from rdkit import Chem
from rdkit.Chem import Descriptors
#CH - importing 3 new modules
import io
import numpy as np
import pickle
from pathlib import Path

#========================================
# CH - Helper Functions to get the dataframes
# =======================================
def fetch_chembl_data(drug_names, max_ic50_per_drug=100):
    molecule_client = new_client.molecule
    activity_client = new_client.activity
    mol_records = []
    ic50_records = []

    for name in drug_names:
        mols = molecule_client.filter(pref_name__iexact=name).only(
            ["molecule_chembl_id", "pref_name", "molecule_structures"]
        )
        if not mols:
            print(f"[ChEMBL] No match found for {name}")
            continue

        mol = mols[0]
        chembl_id = mol["molecule_chembl_id"]
        structures = mol.get("molecule_structures") or {}
        smiles = structures.get("canonical_smiles")

        mol_records.append(
            {"drug_name": name, "chembl_id": chembl_id, "smiles": smiles}
        )

        activities = activity_client.filter(
            molecule_chembl_id=chembl_id,
            standard_type="IC50",
            standard_units="nM",
        ).only(
            [
                "molecule_chembl_id",
                "target_chembl_id",
                "target_pref_name",
                "standard_value",
                "standard_units",
                "pchembl_value",
                "assay_type",
            ]
        )[:max_ic50_per_drug]

        for act in activities:
            act["drug_name"] = name
            ic50_records.append(act)

    return pd.DataFrame(mol_records), pd.DataFrame(ic50_records)


# ==========================================
# 2. RDKit: Compute Molecular Descriptors for later
# ==========================================

def save_rdkit_descriptors(mol_df, timestamp):
    if mol_df.empty:
        return pd.DataFrame()
    # Creates a dataframe file with information needed
    descriptor_rows = []
    for _, row in mol_df.iterrows():
        smiles = row.get("smiles")
        if not smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
    #Adding descriptors, written by CH
        desc = {
            "drug_name": row["drug_name"],
            "chembl_id": row["chembl_id"],
            "MolWt": Descriptors.MolWt(mol),
            "LogP": Descriptors.MolLogP(mol),
            "TPSA": Descriptors.TPSA(mol),
            "HBD": Descriptors.NumHDonors(mol),
            "HBA": Descriptors.NumHAcceptors(mol),
            "RotatableBonds": Descriptors.NumRotatableBonds(mol),
            "RingCount": Descriptors.RingCount(mol),
            "QED": Descriptors.qed(mol),
        }
        descriptor_rows.append(desc)
    df = pd.DataFrame(descriptor_rows)
    # Saving out dataframe to csv file for later -SRM
    df.to_csv(f"./output/models/drug_info/{timestamp}_rdkit.csv", index = False)

# ==========================================
# 3. LINCS L1000: Fetch Perturbation Signatures (via iLINCS API)
# ==========================================
def fetch_lincs_signatures(drug_names, max_sigs_per_drug=3):
    """Queries the iLINCS REST API to find L1000 chemical perturbagen signatures
    and downloads the differential expression (z-scores/logFC) for 978 landmark genes.
    """
    # MUST use https:// so requests.post() does not drop payload on HTTP->HTTPS redirect
    #CH explain
    base_api = "https://www.ilincs.org" + "/api"
    search_url = base_api + "/SignatureMeta/findTermWithSynonyms"
    download_url = base_api + "/ilincsR/downloadSignature"
    all_signatures = []

    for drug in drug_names:
        params = {"term": drug, "library": "LIB_5", "limit": max_sigs_per_drug}
        res = requests.get(search_url, params=params, timeout=30)
        if res.status_code != 200 or not res.text.strip():
            print(f"[LINCS] Metadata search failed for {drug} (HTTP {res.status_code})")
            continue

        raw_meta = res.json()
        meta_list = raw_meta if isinstance(raw_meta, list) else raw_meta.get("data", [])
        if not meta_list:
            print(f"[LINCS] No L1000 signatures found for {drug}")
            continue

        for sig_meta in meta_list[:max_sigs_per_drug]:
            sig_id = sig_meta.get("signatureid")
            cell_line = sig_meta.get("cellline")
            conc = sig_meta.get("concentration")
            time = sig_meta.get("time")

            payload = {"sigID": sig_id, "noOfTopGenes": 978, "display": "true"}
            sig_res = requests.post(download_url, data=payload, timeout=30)

            if sig_res.status_code != 200 or not sig_res.text.strip():
                print(
                    f"[LINCS] Failed for {sig_id} "
                    f"(HTTP {sig_res.status_code}): {sig_res.text[:150]}"
                )
                continue

            raw_sig = sig_res.json()
            if isinstance(raw_sig, list):
                sig_data = raw_sig
            else:
                data_field = raw_sig.get("data", {})
                sig_data = (
                    data_field
                    if isinstance(data_field, list)
                    else data_field.get("signature", [])
                )

            if not sig_data:
                print(f"[LINCS] Parsed JSON had no signature rows for {sig_id}: {list(raw_sig.keys()) if isinstance(raw_sig, dict) else type(raw_sig)}")
                continue

            df_sig = pd.DataFrame(sig_data)
            df_sig["drug_name"] = drug
            df_sig["signature_id"] = sig_id
            df_sig["cell_line"] = cell_line
            df_sig["concentration"] = conc
            df_sig["time"] = time
            all_signatures.append(df_sig)

    if all_signatures:
        return pd.concat(all_signatures, ignore_index=True)
    return pd.DataFrame()
# ==========================================
# 4. GDSC: Fetch Drug Sensitivity (IC50) Data
# ==========================================
def fetch_gdsc_ic50(drug_names):
    """Downloads the GDSC2 fitted dose-response Excel matrix from Sanger
    and filters for the target drugs.
    """
    gdsc2_url = (
        "https://cog.sanger.ac.uk"
        + "/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx"
    )
    try:
        print("[GDSC] Downloading GDSC2 fitted dose-response table (~21 MB)...")
        response = requests.get(gdsc2_url, verify=False, timeout=60)
        response.raise_for_status()

        df_gdsc = pd.read_excel(io.BytesIO(response.content), engine="openpyxl")

        mask = df_gdsc["DRUG_NAME"].str.lower().isin([d.lower() for d in drug_names])
        filtered = df_gdsc[mask][
            [
                "DRUG_NAME",
                "CELL_LINE_NAME",
                "TCGA_DESC",
                "LN_IC50",
                "AUC",
                "Z_SCORE",
            ]
        ].copy()

        filtered["IC50_uM"] = np.exp(filtered["LN_IC50"])
        return filtered

    except Exception as e:
        print(f"[GDSC] Direct bulk download failed ({e}).")
        return pd.DataFrame()


# ==========================================
# CH - Helper functions to prep dataframes
# ==========================================

def prepare_gdsc_matrix(df_gdsc: pd.DataFrame) -> pd.DataFrame:
  """Pivots long GDSC output into a (n_drugs, n_cell_lines) LN_IC50 matrix."""
  # Standardize names to maximize overlap with bulk expression columns
  df = df_gdsc.copy()
  df["DRUG_NAME"] = df["DRUG_NAME"].str.strip().str.upper()
  df["CELL_LINE_NAME"] = (
      df["CELL_LINE_NAME"]
      .str.strip()
      .str.upper()
      .str.replace(r"[^A-Z0-9]", "", regex=True)
  )

  # Average duplicate drug-cell line screens if multiple screen IDs exist
  sens_matrix = df.pivot_table(
      index="DRUG_NAME",
      columns="CELL_LINE_NAME",
      values="LN_IC50",
      aggfunc="mean",
  )
  return sens_matrix


def prepare_lincs_matrix(df_lincs: pd.DataFrame) -> pd.DataFrame:
  """Aggregates LINCS L1000 z-scores across replicates/cell lines into a
    (n_landmark_genes, n_drugs) consensus perturbation signature matrix.
    """
  df = df_lincs.copy()
  df["drug_name"] = df["drug_name"].str.strip().str.upper()

  # Identify the gene symbol and differential expression columns from iLINCS
  # (iLINCS typically returns 'Name_GeneSymbol' and 'Value_LogDiffExp' or 'Significance_pvalue')
  gene_col = (
      "Name_GeneSymbol" if "Name_GeneSymbol" in df.columns else "gene_symbol"
  )
  val_col = (
      "Value_LogDiffExp" if "Value_LogDiffExp" in df.columns else "z_score"
  )

  df[gene_col] = df[gene_col].str.strip().str.upper()

  # Consensus signature per drug (median across cell lines/concentrations)
  lincs_matrix = df.pivot_table(
      index=gene_col, columns="drug_name", values=val_col, aggfunc="median"
  )
  return lincs_matrix


def prepare_chembl_potency(df_chembl_ic50: pd.DataFrame) -> pd.Series:
  """Summarizes ChEMBL biochemical IC50s (nM) into median pChEMBL potency per drug

    as a fallback/prior when cell-line screens are sparse.
    """
  df = df_chembl_ic50.copy()
  df["drug_name"] = df["drug_name"].str.strip().str.upper()
  df["standard_value"] = pd.to_numeric(df["standard_value"], errors="coerce")

  # Convert nM IC50 to log(uM) scale comparable to GDSC LN_IC50
  df = df[df["standard_value"] > 0]
  df["ln_ic50_uM"] = np.log(df["standard_value"] / 1000.0)

  return df.groupby("drug_name")["ln_ic50_uM"].median()

# ===============================================
# 2. Utilize Dr. Wesley Ex Code Provided
# ===============================================

def compute_node_drug_sensitivity(
    sc_node_expr: pd.DataFrame,
    bulk_cell_expr: pd.DataFrame,
    bulk_drug_sens: pd.DataFrame,
    min_corr_threshold: float = 0.0,
    temperature: float = 0.1,
) -> pd.DataFrame:
  """
    Correlates single-cell tree node expression profiles with bulk cell lines

    to infer synthetic drug sensitivity scores for each hierarchy node.

    Parameters:
    -----------
    sc_node_expr : pd.DataFrame
        Expression matrix of shape (n_genes, n_nodes) representing aggregated
        expression (e.g., mean or pseudobulk) for each bubble/subcluster.
    bulk_cell_expr : pd.DataFrame
        Reference bulk expression matrix of shape (n_genes, n_cell_lines).
    bulk_drug_sens : pd.DataFrame
        Drug sensitivity matrix (e.g., IC50 or AUC) of shape (n_drugs,
        n_cell_lines).
        Lower values typically indicate higher drug sensitivity.
    min_corr_threshold : float
        Minimum correlation required for a bulk cell line to contribute to a
        node's score.
    temperature : float
        Softmax temperature parameter to sharpen or smooth cell-line similarity
        weights.

    Returns:
    --------
    pd.DataFrame
        Predicted sensitivity score matrix of shape (n_drugs, n_nodes).
    """
  # 1. Align genes across single-cell nodes and bulk reference
  common_genes = sc_node_expr.index.intersection(bulk_cell_expr.index)
  if len(common_genes) < 50:
    raise ValueError(
        f"Insufficient overlapping genes ({len(common_genes)}) for reliable"
        " correlation."
    )

  sc_aligned = sc_node_expr.loc[common_genes]
  bulk_aligned = bulk_cell_expr.loc[common_genes]

  # Align cell lines between bulk expression and bulk drug sensitivity
  common_cells = bulk_aligned.columns.intersection(bulk_drug_sens.columns)
  bulk_aligned = bulk_aligned[common_cells]
  sens_aligned = bulk_drug_sens[common_cells]

  # 2. Compute Spearman rank correlation between each tree node and each bulk cell line
  # Combine matrices to compute pairwise correlations efficiently
  combined = pd.concat([sc_aligned, bulk_aligned], axis=1)
  corr_matrix, _ = spearmanr(combined, axis=0)

  n_nodes = sc_aligned.shape[1]
  # Extract the sub-matrix of shape (n_nodes, n_cell_lines)
  node_to_cell_corr = pd.DataFrame(
      corr_matrix[:n_nodes, n_nodes:],
      index=sc_aligned.columns,
      columns=common_cells,
  )

  # 3. Convert correlations into normalized similarity weights
  # Clip correlations below threshold to prevent negative weights
  clipped_corr = node_to_cell_corr.clip(lower=min_corr_threshold)

  # Apply softmax with temperature scaling across cell lines for each node
  # Subtracting max for numerical stability
  scaled_corr = clipped_corr.div(temperature)
  exp_weights = np.exp(scaled_corr.sub(scaled_corr.max(axis=1), axis=0))

  # Zero out entries that did not meet the threshold before normalizing
  exp_weights[node_to_cell_corr <= min_corr_threshold] = 0.0
  weights = exp_weights.div(exp_weights.sum(axis=1), axis=0).fillna(0.0)

  # 4. Compute synthetic sensitivity score per node (weighted average)
  # Handle missing drug values (NaNs) per drug-node pair cleanly
  sensitivity_scores = pd.DataFrame(
      index=sens_aligned.index, columns=sc_aligned.columns, dtype=float
  )

  for drug in sens_aligned.index:
    drug_values = sens_aligned.loc[drug]
    valid_cells = drug_values.dropna().index

    if len(valid_cells) == 0:
      sensitivity_scores.loc[drug] = np.nan
      continue

    # Re-normalize weights over cell lines tested for this specific drug
    w_valid = weights[valid_cells]
    w_norm = w_valid.div(w_valid.sum(axis=1), axis=0).fillna(0.0)

    # Dot product: (n_nodes, n_valid_cells) @ (n_valid_cells,) -> (n_nodes,)
    sensitivity_scores.loc[drug] = w_norm.dot(drug_values[valid_cells])

  return sensitivity_scores


# ==========================================
# CH - Compute LINCS scores
# ==========================================
def compute_lincs_reversal_scores(
    sc_node_expr: pd.DataFrame, lincs_sig_matrix: pd.DataFrame
) -> pd.DataFrame:
  """Computes signature reversal scores (n_drugs, n_nodes).

    More negative values mean the drug downregulates genes highly expressed in
    that node.
    """
  # Center node expression across nodes so we compare relative node-specific states
  sc_centered = sc_node_expr.sub(sc_node_expr.mean(axis=1), axis=0)

  common_genes = sc_centered.index.intersection(lincs_sig_matrix.index)
  if len(common_genes) < 30:
    raise ValueError(
        f"Only {len(common_genes)} overlapping landmark genes found for LINCS."
    )

  sc_sub = sc_centered.loc[common_genes]
  lincs_sub = lincs_sig_matrix.loc[common_genes].fillna(0.0)

  # Spearman correlation between each drug signature and each node's relative expression
  combined = pd.concat([lincs_sub, sc_sub], axis=1)
  corr_mat, _ = spearmanr(combined, axis=0)

  n_drugs = lincs_sub.shape[1]
  reversal_scores = pd.DataFrame(
      corr_mat[:n_drugs, n_drugs:], index=lincs_sub.columns, columns=sc_sub.columns
  )
  return reversal_scores

#=============================
# SRM Graph Helpers
#===========================
def get_centroids(G: nx.Graph):
    cols = {}
    tips = [n for n in G if G.out_degree(n) == 0]
    symbols = G.graph["hvgs_symbol"]
    for tip in tips:
        cols[tip] = G.nodes[tip]["hvg_mean_expr"]
    df = pd.DataFrame(cols, index=symbols)
    return df

# ==========================================
# CH - Run on datasets
# ==========================================


# Modifications to method by SRM to fit into Main
# Listed after change with -SRM

def scoring(FILES,timestamp, DRUGS=["Erlotinib", "Temozolomide", "Palbociclib"]):
    #added this script as scoring instead of main, and moved the loop to go through list of initial
    #files that were provided earlier and default drugs -SRM
    print("Fetching chembl data")
  # CH - Pull drug data from download_drug_info script
    df_mols, df_chembl_ic50 = fetch_chembl_data(DRUGS, max_ic50_per_drug=100)
    print("Fetching LINCS1000 signatures")
    df_lincs = fetch_lincs_signatures(DRUGS, max_sigs_per_drug=3)
    print("Fetching GDSC IC50")
    df_gdsc = fetch_gdsc_ic50(DRUGS)
    print("Fetching and Saving RDKit_descriptors")
    save_rdkit_descriptors(df_mols, timestamp)

#Having it loop through, they all have the same paths
# add function from before. - SRM
    GRAPH_DIR =Path("./output/networkx")
    for file in FILES:
        print("Loading NetworkX Graph")
        with open(f"{GRAPH_DIR}/{file.stem}_nx.pkl", "rb") as f:
            G = pickle.load(f)

    # Create centroids from graph -SRM
        print("Getting Centroid Data")
        sc_profiles = get_centroids(G)

  # 2. Load your real single-cell bubble/node expression & reference bulk expression
  # sc_profiles: (n_genes, n_nodes) -> e.g., mean log-normalized expression per bubble
  # bulk_profiles: (n_genes, n_cell_lines) -> e.g., GDSC/CCLE baseline expression matrix
    #
    #sc_profiles = pd.read_csv("sc_bubble_node_expr.csv", index_col=0)
        bulk_profiles = pd.read_csv(
            "./bulk_expression/gdsc_standardized_genes_x_cell_lines.csv",
            index_col=0)

  # Make all gene names capitalized - CH
        sc_profiles.index = sc_profiles.index.str.strip().str.upper()
        bulk_profiles.index = bulk_profiles.index.str.strip().str.upper()
        bulk_profiles.columns = (
        bulk_profiles.columns.str.strip().str.upper().str.replace(r"[^A-Z0-9]", "", regex=True))

  # 3. Convert helper outputs to matrices -CH
        print("Creating healper outputs")
        gdsc_sens_matrix = prepare_gdsc_matrix(df_gdsc)
        lincs_sig_matrix = prepare_lincs_matrix(df_lincs)
        chembl_fallback = prepare_chembl_potency(df_chembl_ic50)

  # 4. Score nodes using GDSC cell-line correlation -CH
        print("Starting scoring")
        gdsc_node_scores = compute_node_drug_sensitivity(
            sc_node_expr=sc_profiles,
            bulk_cell_expr=bulk_profiles,
            bulk_drug_sens=gdsc_sens_matrix,
            min_corr_threshold=0.1,
            temperature=0.05)

  # If the drug is not in GDSC, fill in with ChEMBL ln(IC50) -CH
        missing_drugs = chembl_fallback.index.difference(gdsc_node_scores.index)
        for drug in missing_drugs:
            gdsc_node_scores.loc[drug] = chembl_fallback.loc[drug]

  # 5. Score nodes using LINCS L1000 transcriptional reversal -CH
        lincs_node_scores = compute_lincs_reversal_scores(
            sc_node_expr=sc_profiles, lincs_sig_matrix=lincs_sig_matrix
        )

  # 6. Combine GDSC sensitivity and LINCS reversal into one node-drug table -CH
        combined_summary = pd.DataFrame({
            "GDSC_Pred_LN_IC50": gdsc_node_scores.stack(),
            "LINCS_Reversal_Corr": lincs_node_scores.stack()})

        combined_summary.index.names = ["Drug", "Node"]
        print("Completed scoring")

        # Return out the combined_summary and save with time stamping.
        combined_summary.to_csv(f"./output/models/scoring/{file.stem}_{timestamp}_scoring.csv")
        print("\nCombined Node-Level Drug Sensitivity & Signature Reversal:")
        print(combined_summary.round(3))


if __name__ == "__main__":
    print("GDSC_drug_sensitivity_score : is intended to be imported and not executed")