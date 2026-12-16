# coding: utf-8
# Author: Sharon Mathys
# Class: CS 223
# Project: Make Human Biology Computable
# Script: Takes scBubbleTree exports and processed Anndata files
# Creates a labeled NetworkX graph that exports out. By Sharon Mathys

import pandas as pd
import numpy as np
import anndata as ad
import scanpy as sc
import networkx as nx
from pathlib import Path
import mygene
import pickle

def create_tree(G, edge_path):
    # Read IDs and labels as text so they are not turned into floats
    edges = pd.read_csv(edge_path, dtype={"parent": int, "child": int,
                                      "label": str, "length":float, "is_tip": bool})

    # Creates the nodes using the edges csv file exported previously
    # Uses itertuples to be a little more memory efficient and keep data types.
    # First adds all the nodes and then adds the weights and directions (always parent to child)
    for row in edges.itertuples(index=False):
        G.add_node(row.child, is_tip = row.is_tip,label = row.label if row.is_tip else None)
        if row.parent not in G:
            G.add_node(row.parent , is_tip = False, label = None)

        weight = row.length
        G.add_edge(row.parent, row.child, weight = float(weight) if weight == weight else 0.0)
        # if weight == weight is just to deal with N/As or empty values
        # A row with an empty parent just describes the root.
        # Should not have one, but just in case
        if pd.notna(row.parent):
            length = row.length if pd.notna(row.length) else 0.0
            G.add_edge(row.parent, row.child, length=length)
    #no need to return as graph object should be modified in place


# function that maps the bubble clusters to samples to the open adata file
# uses the assignment csv to assign samples to bubbles
def map_bubbles(adata, csv_path):
    #opens the saved file (assignment)
    scbt_df = pd.read_csv(csv_path)
    clusters = scbt_df.set_index("cell_id")["bubble_cluster"]

    # adding this
    adata.obs["bubbles"] = adata.obs_names.map(clusters)
    # convert this new grouping as category. Allows for easier graphing later if needed
    adata.obs["bubbles"] = adata.obs["bubbles"].astype("category")

    # making sure only the cells that got bubbles get in here
    # refiltering the dataset
    adata = adata[adata.obs["bubbles"].notna()].copy()

#takes a list of ensembl ids and returns symbols
# if id does not exist, keep ensembl id
def id_to_symbol(list):
    mgene = mygene.MyGeneInfo()
    result = mgene.querymany(
        list,
        scopes=["entrezgene", "ensembl.gene"],
        fields="symbol",
        species="human",
        size=1
    )
    best = {}
    for item in result:
        q = str(item["query"])
        if q not in best:
            best[q] = item.get("symbol")

    return [best.get(str(i)) or i for i in list]


def scbt_to_nx(file):
    # From the processed output file that is a .h5ad pull the requisite values
    # use this to find the scbt files as well


    if isinstance(file, Path):
        file_obj = file
    else:
        file_obj = Path(file)

    INPUT_FILE = Path(f"./output/processed/{file_obj.stem}_processed.h5ad")


    # making sure it's a file object. May need to revamp
    # allows for programattic names
    adata = ad.read_h5ad(INPUT_FILE)


    # load the exported edge list to make the initial networkx graph
    print("Initializing Graph")
    G = nx.DiGraph(name=file_obj.stem)  # graph object we will be using

    # as part of the metadata, add hgvs list
    print("Adding ENSEMBL IDs and Gene Symbols to Graph")
    ## Changing this up in order to transform gene symbols
    hvgs_ensembl = adata.var_names[np.abs(adata.varm["PCs"]).sum(axis=1) > 0]
    G.graph["hvgs_ensembl"] = hvgs_ensembl
    print("added hvgs ensembl ids")

    try:
        hvgs_symbol = id_to_symbol(hvgs_ensembl)
        G.graph["hvgs_symbol"] = hvgs_symbol
        print("added hvgs symbols")
    except:
        print("unable to add gene_symbols")

    # add edges to the graph object
    print("Adding Edges and Nodes)")
    create_tree(G, f"./output/scbt/{file_obj.stem}_scbt_edges.csv")

    print("Calculating per Cluster")
    # add the clusters back to adata object for calculations
    map_bubbles(adata, f"./output/scbt/{file_obj.stem}_scbt_assign.csv")

    # Now that hvgs are calculated and bubbles/clusters in adata, can group
    # and calculate centroid

    agg_hvgs = sc.get.aggregate(adata[:, adata.var['highly_variable']], by="bubbles",
                                func="mean")
    agg_mg = sc.get.aggregate(adata, by="bubbles", func="mean")

    centroids = agg_hvgs.layers["mean"]

    #agg_hvgs.to_df(layer="mean").to_csv(f"./output/{file_obj.stem}_centroids.csv", index=False)
    print("Obtaining Marker Genes per Cluster")
    sc.tl.rank_genes_groups(
        adata,
        groupby="bubbles",
        method="wilcoxon",
        n_genes=30)
    # add hvg data per cluster to the nodes
    # also add the marker gene data per node
    #print("Saving Bubble and Marker Genes Data to File")
    #adata.write_h5ad(file)
    print("Adding Metadata to Tips")
    counts = pd.read_csv(f"./output/scbt/{file_obj.stem}_scbt_sum.csv", dtype={"label": str})
    counts = counts.set_index("label")

    for node, d in G.nodes(data=True):
        if not d.get("is_tip"):
            continue
        cluster = str(d.get("label"))
        if cluster in agg_hvgs.obs_names:

            d["hvg_mean_expr"] = agg_hvgs[cluster].layers["mean"].ravel()
            # calculate out marker gene information
            mg_df = sc.get.rank_genes_groups_df(adata, group=cluster)
            # filter out those with high p-values and no changes
            mg_df = mg_df[(mg_df.pvals_adj < 0.05) & (mg_df.logfoldchanges > 0)]
            # keep top 20
            mg_df = mg_df.sort_values("scores", ascending=False).head(20).copy()
            # add columns: gene symbols
            try:
                mg_df["symbol"] = mg_df["names"].map(adata.var["gene_symbols"])
            except:
                print("Cannot map gene symbols")
            # adding aggregated expression in this cluster versus all cells
            mg_expr = agg_mg[cluster][:, mg_df["names"]].layers["mean"].ravel().tolist()
            mg_df["mean_expr"] = mg_expr

            #cleaning up in order before attaching
            try:
                mg_df = (mg_df[["symbol","names","mean_expr","logfoldchanges","scores","pvals_adj"]]
                        .rename(columns={"symbol":"gene_name", "names":"gene_id"})
                        .reset_index(drop=True))
            except:
                mg_df = (mg_df[["names", "mean_expr", "logfoldchanges", "scores", "pvals_adj"]]
                         .rename(columns={"names": "gene_id"})
                         .reset_index(drop=True))
            d["marker_genes"]= mg_df
        if cluster in counts.index:
            d["cells"] = int(counts.loc[cluster]["Cells"])
            d["p"] = float(counts.loc[cluster]["p"])
            #Adding the final fraction information for each one.


    print("Pickling Graph")
    # save graph object as a pickle
    with open(f"./output/networkx/{file_obj.stem}_nx.pkl", "wb") as f:
        pickle.dump(G, f, protocol=pickle.HIGHEST_PROTOCOL)
    # most recent type of pickle



if __name__ == "__main__":
    print("scbt2nx : is intended to be imported and not executed")