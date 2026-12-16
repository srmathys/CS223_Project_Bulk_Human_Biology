# coding: utf-8
# Author: Sharon Mathys
# Class: CS 223
# Project: Make Human Biology Computable
# Script: Functions related to the model testing, building and use

# Imports for general use
import pandas as pd
import networkx as nx
from pathlib import Path
import pickle
import sys

# imports for predictive modeling
from sklearn.model_selection import KFold, cross_val_predict, train_test_split
from scipy.stats import spearmanr
from sklearn.metrics import r2_score, mean_absolute_error, root_mean_squared_error
from sklearn.ensemble import RandomForestRegressor

#imports for graphing portion
import math
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.patches import Patch


# Helper Functions for Final Graphing and interactivity of Model Predictions
# This was initially for graphing in matplotlib which was not interactive

# To get the fractional kill efficiency
def kill_efficiency(conc, lnIC50):
    # conc in uM and lnIC50 is also in uM
    ic50 = np.exp(lnIC50)
    # Using a Hill value of 1 for this calculation
    viability = 1.0/(1.0+(conc/ic50))
    kill_efficiency = 1.0-viability
    return kill_efficiency

# Adding model results and kill efficiencies to graph
# Initially written by CH and Modified by SRM
def drug_dosed_graph(
        drug_name: str,
        concentration_uM: float,
        G: nx.Graph):

    # Convert concentration to natural log (ln)
    if concentration_uM > 0:
        ln_concentration_uM = float(np.log(concentration_uM))
    else:
        ln_concentration_uM = -np.inf

    # Optional: Store active drug context on the graph metadata
    G.graph["evaluated_drug"] = drug_name
    G.graph["ln_concentration_uM"] = ln_concentration_uM

    # Identify tip (leaf) nodes
    tip_nodes = [n for n, d in G.out_degree() if d == 0]

    # Compare ln(concentration) >= pred_IC50 at each tip node
    for node in tip_nodes:
        pred_val = G.nodes[node].get("pred_lnIC50")

        if pred_val is not None:
            # Functionally affected if dose >= predicted IC50 (at least 50% kill)
            is_affected = bool(ln_concentration_uM >= pred_val)
            G.nodes[node]["affected"] = is_affected
            G.nodes[node]["kill_efficiency"]=kill_efficiency(concentration_uM, pred_val)

        else:
            # If tip node is missing IC50 value
            G.nodes[node]["affected"] = False

    return G

# Matplotlib graphing mostly created through Claude prompting with variable
# definition by SRM where G is being fed a networkx graph object
# Currently unused
def bt_graph(G, file, timestamp):
     root = next(n for n in G if G.in_degree(n) == 0)
     tips = [n for n in G if G.out_degree(n) == 0]
     tipset = set(tips)

     # Radius in data units: area proportional to cell count
     counts = {n: G.nodes[n].get("p", 0) for n in tips}
     max_r, gap, y_step = 0.5, 0.15, 1.5
     radius = {n: max_r * (counts[n] / max(counts.values())) ** 0.5 for n in tips}

     # Layout: tips spaced by their own radii, parents centered over children
     depth = nx.single_source_shortest_path_length(G, root)
     max_depth = max(depth.values())
     bottom = -max_depth * y_step  # y of the shared tip row

     pos, x = {}, 0.0
     prev_r = None
     # Attempt to get all the bubbles on the same row and display like scbubbletree in r
     for n in (n for n in nx.dfs_preorder_nodes(G, root) if n in tipset):
         if prev_r is not None:
             x += prev_r + radius[n] + gap
         pos[n] = (x, bottom)  # all tips on the same row
         prev_r = radius[n]
     for n in nx.dfs_postorder_nodes(G, root):
         if n not in tipset:
             xs = [pos[c][0] for c in G.successors(n)]
             pos[n] = (sum(xs) / len(xs), -depth[n] * y_step)

     # Draw
     width = max(8, pos[tips[-1]][0] * 0.6)
     fig, ax = plt.subplots(figsize=(width, 6))
     for parent, child in G.edges():
          (px, py), (cx, cy) = pos[parent], pos[child]
          if child in tipset:
               cy += radius[child]  # stop at the top of the bubble
          ax.plot([px, cx, cx], [py, py, cy], color="gray", lw=1.5, zorder=1)

    # Add different colors and labels to tips
     for n in tips:
        color = "red" if G.nodes[n].get("affected") else "tab:blue"
        ax.add_patch(Circle(pos[n], radius[n], fc=color, ec="black", lw=0.5, alpha=0.85, zorder=2))
        ax.text(pos[n][0], pos[n][1] - radius[n] - 0.1, G.nodes[n].get("label", n),
                  ha="center", va="top", fontsize=8)

        ke = G.nodes[n].get("kill_efficiency")
        if ke is not None and not (isinstance(ke, float) and math.isnan(ke)):
            ax.text(pos[n][0], pos[n][1], f"{ke:.2f}",
                    ha="center", va="center", fontsize=8, color="white", zorder=3)

     ax.set_aspect("equal")
     ax.autoscale_view()
     ax.margins(0.08)
     ax.legend(handles=[Patch(fc="red", label="affected"), Patch(fc="tab:blue", label="not affected")],
               loc="upper right", frameon=False)
     ax.axis("off")
     plt.title(f"{file.stem}")
     # Save graph for later
     plt.savefig(f"./output/predictions/{file.stem}_{timestamp}.png")
     plt.show()


# Helper functions and main functions to deal with predictions

# creates the centroids and tips dataframe to create X graph
def centroids(G: nx.Graph, Transpose = False):
    cols = {}
    tips = [n for n in G if G.out_degree(n) == 0]
    # prevents duplicates from causing issues if using ensembl ids
    symbols = G.graph["hvgs_ensembl"]
    for tip in tips:
        cols[tip] = G.nodes[tip]["hvg_mean_expr"]

    # exports out in the form of genes x nodes
    df = pd.DataFrame(cols, index=symbols)
    # exports out in the form of nodes x genes
    if Transpose:
        df = df.T
    return df, tips



# Apply the values from prediction to the nodes on the graph
# Save the graph in predictions
def predict_to_graph(FILE, prediction, timestamp):
    with open(f"./output/networkx/{FILE.stem}_nx.pkl", "rb") as f:
        G = pickle.load(f)

    #prediction dataframes has nodes saved as node_id
    for row in prediction.itertuples():

        G.nodes[row.Index]["pred_lnIC50"]=row.pred_lnIC50
        G.nodes[row.Index]["pred_LINCS_reversal"]=row.pred_LINCS_reversal
    # saves the prediction graph as a pickle to reopen later
    with open(f"./output/predictions/{FILE.stem}_{timestamp}_nx.pkl", "wb") as f:
        pickle.dump(G, f, protocol = pickle.HIGHEST_PROTOCOL)
    return G

# Take a model and the dataframe to fit and ensure they are aligned
# prior to running the model
def model_align(model, df):
    df_aligned = df.reindex(columns=model.feature_names_in_,
                            fill_value=0)
    return df_aligned

# Create the
def create_X(FILE, DRUG, RDKIT_PATH = None):
    if RDKIT_PATH is None:
        folder = Path("./output/models/drug_info")
        latest = max(folder.glob("*.csv"), key=lambda p: p.name, default=None)
        if latest is None:
            sys.exit("No rdkit files found")
        else:
            rdk_df = pd.read_csv(latest, header = 0)
    else:
        rdk_df = pd.read_csv(RDKIT_PATH, header=0)

    with open(f"./output/networkx/{FILE.stem}_nx.pkl", "rb") as f:
        G = pickle.load(f)

    drug_info = rdk_df[rdk_df["drug_name"].str.upper() == DRUG.upper()]

    df, nodes = centroids(G, Transpose = True)
    X = pd.concat([df.reset_index(drop = True), drug_info.reset_index(drop=True)],
                  axis = 1).ffill().drop(columns=['drug_name', 'chembl_id'])

    return X, nodes

# This prepares the testing dataframe
# Prior to testing
def modeling_data(FILES, timestamp):
    # Path_list is a list of path objects
    # The drug is which information
    # First need to make the main columns for the dataframe to use
    df_list = []
    for file in FILES:
        # get the graph file that matches
        with open(f"./output/networkx/{file.stem}_nx.pkl", "rb") as f:
            G = pickle.load(f)
        # start building the dataframes with nodes
        df, _ = centroids(G, True)
        df.reset_index(names="node_id", inplace=True)

        # Load matching scores from csv output files - SRM

        scores = pd.read_csv( f"./output/models/scoring/{file.stem}_{timestamp}_scoring.csv", header = 0 )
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
    chem_sig = pd.read_csv(f"./output/models/drug_info/{timestamp}_rdkit.csv", header = 0)
    # convert the drug names to upper to match initial dataframe
    chem_sig["drug_name"] = chem_sig["drug_name"].str.upper()
    full_df = (pd.merge(df, chem_sig,
                  left_on = "Drug", right_on="drug_name", how = "inner")
         .drop(columns = ["drug_name", "chembl_id", "Drug", "node_id"]))
    full_df.rename(columns = {"GDSC_Pred_LN_IC50":"LN_IC50"}, inplace = True)

    # training set without answers
    X = full_df.drop(columns=["LN_IC50","LINCS_Reversal_Corr"]).fillna(0).copy()
    # answer set
    y = full_df[["LN_IC50","LINCS_Reversal_Corr"]].copy()
    return X, y

# Run testing on the parameters for the model being used
def model_test(X, y, params):
    print("Test model performance")
    cv = KFold(n_splits=10, shuffle=True, random_state=42)
    rf = RandomForestRegressor(**params)
    pred = cross_val_predict(rf, X, y, cv=cv)
    for i, name in enumerate(y.columns):
        print( name,"R2:", round(r2_score(y.iloc[:,i], pred[:,i]), 3),
          "MAE:", round(mean_absolute_error(y.iloc[:,i], pred[:,i]), 3),
        "RMSE:",round(root_mean_squared_error(y.iloc[:,i], pred[:,i]), 3),)



# Fitting function that actually creates the model
def model_fit(X, y, params):
    rf = RandomForestRegressor(**params)
    X_train, _,y_train, _ = train_test_split(X, y, test_size=0.2, random_state=42)
    rf.fit(X_train, y_train)
    return rf

# Helper function which saves the model for later use
# specifically labels with timestamp for ease of visual use later
def model_save(model, timestamp):
    # Save for future use using Pickle Find with timestamp
    with open(f"./output/models/{timestamp}_rfmodel.pkl", "wb") as f:
        pickle.dump(model, f, protocol = pickle.HIGHEST_PROTOCOL)

# Loads a model file either direct from a call or the latest model created
# returns the fitted Random Forest Regression model
def model_load(file=None):
    if file is None:
        folder = Path("./output/models/")
        latest = max(folder.glob("*.pkl"), key = lambda p: p.name, default = None)
        if latest is None:
            sys.exit("No model files found")
        else:
            with open(latest, "rb") as f:
                rf = pickle.load(f)
    else:
        with open(f'./output/models/{file.stem}_rfmodel.pkl', 'rb') as f:
            rf = pickle.load(f)
    return rf


def model_predict(model, X, node_ids):
    # Aligns input prior to run
    X_aligned = model_align(model, X)
    # gives back prediction numpyarray with size of rows x 2
    prediction = model.predict(X_aligned)
    prediction = pd.DataFrame(prediction, columns = ["pred_lnIC50","pred_LINCS_reversal"])
    prediction["node_id"] = node_ids
    return prediction

def create_model(FILES, timestamp, fit=True, test=False):
    # Creates a model using the data previously obtained and passed through
    X,y = modeling_data(FILES, timestamp)

    model_params = {"n_estimators": 1000,
                    "max_features": 0.1,  # the sklearn default (all features) is too greedy for 5444 columns
                    "min_samples_leaf": 5,
                    "n_jobs": 4,
                    "random_state": 42}
    if test:
        model_test(X, y, model_params)
    if fit:
        #fits the model and saves it for later use based on timestamp
        model = model_fit(X, y, model_params)
        model_save(model, timestamp)
        X.to_csv(f"./output/models/training_matrix/{timestamp}.csv", index = False)

def run_model(FILE, DRUG, timestamp, model_name = None):
    # load in the model to use (default is last created)
    model = model_load(model_name)
    # Open up the file as graph and create X array for analysis
    X, nodes = create_X(FILE, DRUG, None)
    # Align to the model used
    X = model_align(model, X)
    # Create prediction
    prediction = model_predict(model, X, nodes)
    prediction = prediction.set_index("node_id")
    # Save prediction dataframe to csv for future reference using file and timestamp
    prediction.to_csv(f"./output/predictions/{FILE.stem}_{timestamp}.csv", index = True)
    return prediction


if __name__ == "__main__":
    print("pred_modeling : is intended to be imported and not executed")


