# coding: utf-8
# Adding the information required to do the predictive modeling
import pandas as pd
import numpy as np
import networkx as nx
from pathlib import Path
import pickle

import rdkit
import sklearn.metrics as skm
from sklearn.ensemble import RandomForestClassifier

def centroids(G: nx.Graph, T = False):
    cols = {}
    tips = [n for n in G if G.out_degree(n) == 0]
    symbols = G.graph["hvgs_symbol"]
    for tip in tips:
        cols[tip] = G.nodes[tip]["hvg_mean_expr"]

    # exports out in the form of genes x nodes
    df = pd.DataFrame(cols, index=symbols)
    # exports out in the form of nodes x genes
    if T:
        df = df.T
    return df

# This prepares the testing dataframe
# Prior to testing
def modeling_data(FILE_DIR, RDKIT_PATH):
    # Path_list is a list of path objects
    # The drug is which information
    # First need to make the main columns for the dataframe to use
    df_list = []
    for file in FILE_DIR.iterdir():
        # get the graph file that matches
        with open(f"./output/networkx/{file.stem}_nx.pkl", "rb") as f:
            G = pickle.load(f)

        # start building the dataframes with nodes
        df = centroids(G, True)

        df.reset_index(names="node_id", inplace=True)
        # get the scoring file that matches
        scores = pd.read_csv(f"./output/scoring/{file.stem}_scoring.csv", header =0 )
        drugs = scores["Drug"].unique().tolist()
        temp_list = []
        for drug in drugs:
            temp_df = df.copy()
            temp_merged = (pd.merge(temp_df, scores.loc[scores["Drug"] == drug],
                                   left_on= "node_id", right_on="Node", how= "inner")
                           .drop(columns="Node"))
            temp_list.append(temp_merged)
        df = pd.concat(temp_list, ignore_index=True)
        df_list.append(df)
    df = pd.concat(df_list, ignore_index=True)
    chem_sig = pd.read_csv(RDKIT_PATH, header = 0).iloc[:,1:]
    # convert the drug names to upper to match initial dataframe
    chem_sig["drug_name"] = chem_sig["drug_name"].str.upper()
    full_df = (pd.merge(df, chem_sig,
                  left_on = "Drug", right_on="drug_name", how = "inner")
         .drop(columns = ["drug_name", "chembl_id", "Drug", "node_id"]))
    full_df.rename(columns = {"GDSC_Pred_LN_IC50":"LN_IC50"}, inplace = True)
    # training set without answers
    X = full_df.drop(columns=["LN_IC50","LINCS_Reversal_Corr"]).copy()
    # answer set
    y = full_df[["LN_IC50","LINCS_Reversal_Corr"]].copy()
    return X, y

FILE_DIR = Path("./output/processed_data")
X,y = modeling_data(FILE_DIR, "./drug_output_check/RDKit_descriptors.csv")

