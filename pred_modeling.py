# coding: utf-8

# Helper functions written by SRM
# Adding the information required to do the predictive modeling
#



import pandas as pd
import networkx as nx
from pathlib import Path
import pickle
from sklearn.model_selection import KFold, cross_val_predict, train_test_split
from scipy.stats import spearmanr
from sklearn.metrics import r2_score
from sklearn.ensemble import RandomForestRegressor
from datetime import datetime


# Take a model and the dataframe to fit and ensure they are aligned
# prior to running the model
def rdkit_summary(drugs):


def model_align(model, df):
    df_aligned = df.reindex(columns=model.feature_names_in_,
                            fill_value=0)
    return df_aligned

# Get the centroids as a dataframe for model to build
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
def modeling_data(FILE_DIR, RDKIT_PATH, timestamp):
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
    #Saving in case you want to review later
    full_df.to_csv(f"./output/models/{timestamp}.csv", index = False)
    # training set without answers
    X = full_df.drop(columns=["LN_IC50","LINCS_Reversal_Corr"]).copy()
    # answer set
    y = full_df[["LN_IC50","LINCS_Reversal_Corr"]].copy()
    return X, y

def model_test_separate(X, y, params):
    targets = y.columns.tolist()
    cv = KFold(n_splits=10, shuffle=True, random_state=42)
    for t in targets:
        rf = RandomForestRegressor(**params)

        pred = cross_val_predict(rf, X, y[t], cv=cv)
        print(t, "R2:", round(r2_score(y[t], pred), 3),
              "Spearman:", round(spearmanr(y[t], pred)[0], 3))

def model_test(X, y, params):
    cv = KFold(n_splits=10, shuffle=True, random_state=42)
    rf = RandomForestRegressor(**params)

    pred = cross_val_predict(rf, X, y, cv=cv)
    for i, name in enumerate(y.columns):
        print( name,"R2:", round(r2_score(y.iloc[:,i], pred[:,i]), 3),
          "Spearman:", round(spearmanr(y.iloc[:,i], pred[:,i])[0], 3))



# Fitting function that actually creates the model
def model_fit(X, y, params):
    rf = RandomForestRegressor(**params)
    X_train, _,y_train, _ = train_test_split(X, y, test_size=0.2, random_state=42)
    rf.fit(X_train, y_train)
    return rf

# Helper function which saves the model for later use
def model_save(model):
    # Save for future use using Pickle Find with timestamp
    timestamp = datetime.now().strftime("%Y%m%d-%H%M")
    with open(f"./output/models/{timestamp}_rfmodel.pkl", "wb") as f:
        pickle.dump(model, f, protocol = pickle.HIGHEST_PROTOCOL)

def model_load(file):
    with open(f'./output/models/{file.stem}_rfmodel.pkl', 'rb') as f:
        rf = pickle.load(f)
    return rf

def model_predict(model, X):
    # Aligns input prior to run
    X_aligned = model_align(model, X)
    prediction = model.predict(X_aligned)
    # gives back prediction dataframe with size of rows x 2
    return prediction

def modeling(fit=True, test=False):
    FILE_DIR = Path("./output/processed_data")
    timestamp = datetime.now().strftime("%Y%m%d-%H%M")
    X,y = modeling_data(FILE_DIR, "./drug_output_check/RDKit_descriptors.csv", timestamp)
    model_params = {"n_estimators": 1000,
                    "max_features": 0.1,  # the sklearn default (all features) is too greedy for 5444 columns
                    "min_samples_leaf": 5,
                    "n_jobs": 4,
                    "random_state": 42}
    if test:
        model_test(X, y, model_params)
    if fit:
        model = model_fit(X, y, model_params)
        model_save(model)

