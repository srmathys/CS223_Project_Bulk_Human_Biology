import os
import pandas as pd
import requests
from chembl_webresource_client.new_client import new_client
from rdkit import Chem
from rdkit.Chem import Descriptors
#CH - importing 3 new modules
#import io &  urllib3 to help with fetching from LINCS and GDSC
import io
import urllib3
#import numpy to convert ic50 values to ln
import numpy as np

#NOTE: The framework for this file is based on the provided example
# given by Dr. Wesley.

# CH - Silence warnings when pulling from HTTPS
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

# Target small molecules
DRUGS = ["Erlotinib", "Temozolomide", "Palbociclib"]

#CH - added function to unify naming conventions
def normalize_id(series: pd.Series) -> pd.Series:
  """Strips punctuation/spaces and uppercases cell line names for 1:1 matching."""
  return (
      series.astype(str).str.replace(r"[^A-Za-z0-9]", "", regex=True).str.upper()
  )

# ==========================================
# 1. ChEMBL: Fetch SMILES & IC50 Bioactivities
# ==========================================
#CH - add max ic50 value to speed chembl fetching up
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
        # CH - bug fix for how SMILES data is pulled

        mol_records.append(
            {"drug_name": name, "chembl_id": chembl_id, "smiles": smiles}
        )
        # Fetch IC50 measurements in nM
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
# 2. RDKit: Compute Molecular Descriptors
# ==========================================
def compute_rdkit_descriptors(mol_df):
    #CH -
    if mol_df.empty:
        return pd.DataFrame()

    descriptor_rows = []
    for _, row in mol_df.iterrows():
        smiles = row.get("smiles")
        if not smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue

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

    return pd.DataFrame(descriptor_rows)

# ==========================================
# 3. LINCS L1000: Fetch Perturbation Signatures (via iLINCS API)
# ==========================================
def fetch_lincs_signatures(drug_names, max_sigs_per_drug=3):
    """Queries the iLINCS REST API to find L1000 chemical perturbagen signatures
    and downloads the differential expression (z-scores/logFC) for 978 landmark genes.
    """
    #CH - updated how iLINCS API is queried using requests package
    base_api = "https://www.ilincs.org" + "/api"
    search_url = base_api + "/SignatureMeta/findTermWithSynonyms"
    download_url = base_api + "/ilincsR/downloadSignature"
    all_signatures = []

    for drug in drug_names:
        # Step A: Search metadata for LINCS chemical perturbagen signatures (LIB_5)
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
        # Step B: Download the gene-level signature data for top matching conditions
        for sig_meta in meta_list[:max_sigs_per_drug]:
            sig_id = sig_meta.get("signatureid")
            cell_line = sig_meta.get("cellline")
            conc = sig_meta.get("concentration")
            time = sig_meta.get("time")

            payload = {"sigID": sig_id, "noOfTopGenes": 978, "display": "true"}
            sig_res = requests.post(download_url, data=payload, timeout=30)

            #CH - added to deal with API crashing errors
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
    """GDSC (Cancerrxgene) provides bulk fitted dose-response matrices rather than
        a per-compound REST endpoint. This function streams/filters GDSC2 fitted data
        or queries the PharmacoDB / CellMiner REST alternative if bulk files move.
        """
    #CH - Updated GDSC website and query by using requests and io packages
    gdsc2_url = (
        "https://cog.sanger.ac.uk"
        + "/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx"
    )
    try:
        print("[GDSC] Downloading GDSC2 fitted dose-response table (~21 MB)...")
        #CH - added to pull data from GDSC HTTP using requests
        response = requests.get(gdsc2_url, verify=False, timeout=60)
        response.raise_for_status()

        #CH - updated to pull using io package
        df_gdsc = pd.read_excel(io.BytesIO(response.content), engine="openpyxl")

        # Filter case-insensitively for target drugs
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
        # Convert natural log IC50 (uM) to standard uM
        filtered["IC50_uM"] = np.exp(filtered["LN_IC50"])
        return filtered

    except Exception as e:
        print(f"[GDSC] Direct bulk download failed ({e}).")
        return pd.DataFrame()

#CH - Added function to get gene x cell line matrix from Sanger
# for creating drug sensitivity score
# ================================================================
# 5. GDSC: Fetch Standardized Bulk Expression (Genes x Cell Lines)
# =================================================================
def fetch_gdsc_bulk_expression(
    data_dir="./data", normalize_cell_lines=True
) -> pd.DataFrame:

  os.makedirs(data_dir, exist_ok=True)

  # Path to the standardized GDSC matrix
  url = "/".join([
      "https://maayanlab.cloud",
      "static",
      "hdfs",
      "harmonizome",
      "data",
      "gdsc",
      "gene_attribute_matrix_standardized.txt.gz",
  ])

  raw_local_path = os.path.join(
      data_dir, "gdsc_gene_attribute_matrix_standardized.txt.gz"
  )
  clean_local_path = os.path.join(
      data_dir, "gdsc_standardized_genes_x_cell_lines.csv"
  )

  # If it exists, load pre-cleaned CSV
  if os.path.exists(clean_local_path):
    print(f"[GDSC Expr] Loading cached clean matrix from {clean_local_path}...")
    return pd.read_csv(clean_local_path, index_col=0)

  # Remove any corrupted downloads from failed attempts
  if os.path.exists(raw_local_path) and os.path.getsize(raw_local_path) < 10000:
    os.remove(raw_local_path)

  # Downloading raw matrix from GDSC
  if not os.path.exists(raw_local_path):
    print(f"[GDSC Expr] Downloading standardized matrix to {raw_local_path}...")
    headers = {
        "User-Agent": (
            "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) "
            "AppleWebKit/537.36 (KHTML, like Gecko) "
            "Chrome/120.0.0.0 Safari/537.36"
        )
    }
    res = requests.get(url, headers=headers, timeout=60)
    res.raise_for_status()
    with open(raw_local_path, "wb") as f:
      f.write(res.content)

  df_raw = pd.read_csv(
      raw_local_path,
      sep="\t",
      compression="gzip",
      header=[0, 1, 2],
      index_col=[0, 1, 2],
  )
  #Cleaning up matrix to be rows "Gene Symbol" and columns "Cellline"
  df_expr = df_raw.copy()
  df_expr.index = df_expr.index.get_level_values(0).astype(str).str.strip()
  df_expr.columns = df_expr.columns.get_level_values(0).astype(str).str.strip()

  if normalize_cell_lines:
    df_expr.columns = normalize_id(pd.Series(df_expr.columns))

  df_expr.index.name = "GeneSymbol"
  df_expr.columns.name = "CellLine"
  df_expr = df_expr.apply(pd.to_numeric, errors="coerce")
  df_expr = df_expr.groupby(level=0).mean()

  df_expr.to_csv(clean_local_path)
  print(f"[GDSC Expr] Saved clean matrix to {clean_local_path}")
  return df_expr


# ==========================================
# Execute Pipeline
# ==========================================
if __name__ == "__main__":
    print("--- 1. Querying ChEMBL ---")
    df_mols, df_chembl_ic50 = fetch_chembl_data(DRUGS, max_ic50_per_drug=100)
    print(f"Retrieved {len(df_chembl_ic50)} ChEMBL IC50 records.")
    print(f"{df_chembl_ic50.head(10)}")

    print("\n--- 2. Computing RDKit Descriptors ---")
    df_descriptors = compute_rdkit_descriptors(df_mols)
    if not df_descriptors.empty:
        print(df_descriptors[["drug_name", "MolWt", "LogP", "TPSA", "QED"]])
    else:
        print("No RDKit descriptors generated.")

    print("\n--- 3. Querying LINCS L1000 via iLINCS ---")
    df_lincs = fetch_lincs_signatures(DRUGS, max_sigs_per_drug=2)
    print(f"Retrieved {len(df_lincs)} gene-level perturbation rows.")
    print(f"{df_lincs.head(10)}")

    print("\n--- 4. Fetching GDSC2 Cell Line IC50s ---")
    df_gdsc = fetch_gdsc_ic50(DRUGS)
    print(f"Retrieved {len(df_gdsc)} GDSC cell-line sensitivity records.")
    print(f"{df_gdsc.head(10)}")

    #CH - added print statements for #5
    print("\n--- 5. Fetching Standardized GDSC Bulk Expression Matrix ---")
    df_gdsc_expr = fetch_gdsc_bulk_expression(
        data_dir="./data", normalize_cell_lines=True
    )