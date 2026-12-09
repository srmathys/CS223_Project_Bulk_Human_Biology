# coding: utf-8

# Helper file programmed by Sharon
# The linkage file that runs as part of the main
# It will take the processed data file in output
# run scbubbletree, and export out a networkx file
# saved as a pickle object

import networkx as nx
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import pickle
from pathlib import Path
import rpy2.robjects as ro
from rpy2.robjects import default_converter, numpy2ri, pandas2ri
from rpy2.robjects.packages import importr
from rpy2.robjects.conversion import localconverter


# Tree creation helper function. Will be called inside the main function used
def create_tree(G, csv_path):
    # Read IDs and labels as text so they are not turned into floats
    edges = pd.read_csv(csv_path, dtype={"parent": int, "child": int,
                                      "label": str, "length":float, "is_tip": bool})
    #Creates the nodes using the edges csv file exported previously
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

    sc.tl.rank_genes_groups(
        adata,
        groupby="bubbles",
        method="wilcoxon")


# from online, Rego through
def get_optimal_pcs(adata, cum_var_thresh=0.90, min_pc_var=0.03, drop_thresh=0.001):
    try:
        var_ratio = adata.uns["pca"]["variance_ratio"]
        cum_var = np.cumsum(var_ratio)

        # Condition A: cumulative variance > 90% and individual PC < 5%
        cond_a = np.where((cum_var > cum_var_thresh) & (var_ratio < min_pc_var))[0]
        co1 = cond_a[0] + 1 if len(cond_a) > 0 else len(var_ratio)

        # Condition B: difference between consecutive PCs > 0.1%
        diffs = var_ratio[:-1] - var_ratio[1:]
        cond_b = np.where(diffs > drop_thresh)[0]
        co2 = cond_b[-1] + 1 if len(cond_b) > 0 else len(var_ratio)

        return int(min(co1, co2))
    except:
        columns = adata.obsm["X_pca"].shape[1]
        if columns < 51:
            return -1
        else:
            return 50


def scBubbletreeToNetworkX(file, pca_val=None):
    # From the processed output file that is a .h5ad pull the requisite values
    # Feed these values into scBubbleTree
    if isinstance(file, Path):
        file_obj = file
    else:
        file_obj = Path(file)
    # making sure it's a file object. May need to revamp
    # allows for programattic names
    adata = ad.read_h5ad(file_obj)
    # Should I do backend loading if it's rather large? probably

    if pca_val is None:
        # programatically determine the optimal pca value if it's less than 50
        pca_val = get_optimal_pcs(adata)
    if pca_val == -1:
        pca_matrix = adata.obsm['X_pca']
    else:
        pca_matrix = adata.obsm['X_pca'][:, :pca_val]

    samples = adata.obs_names.to_numpy().astype(str)

    scbt = importr('scBubbletree')
    base = importr('base')

    # check that samples and matrix match

    print(f"The shape of the cells input: {samples.shape}")
    print(f"The shape of the pca_matrix:{pca_matrix.shape}")


    ### import over into R
    with localconverter(default_converter + numpy2ri.converter + pandas2ri.converter):
        ro.globalenv['pca_matrix'] = pca_matrix
        ro.globalenv['samples'] = ro.StrVector(samples)
        ro.globalenv['file_name']= ro.StrVector([file_obj.stem]) #to get the names labled
        ro.globalenv["out_dir"]= ro.StrVector(['./output/scbt_data']) #specify

    # Following script below
    # out is a function that just creates better path object
    ro.r("""
    suppressPackageStartupMessages({library(scBubbletree)})

    rownames(pca_matrix) <- samples
    bubbletree <- get_bubbletree_graph(x = pca_matrix,
                          r = 0.8,
                          algorithm = "Leiden",
                          n_start = 20,
                          iter_max = 100,
                          knn_k = 50,
                          cores = 1, 
                          B = 300,
                          N_eff = 200,
                          round_digits = 1,
                          show_simple_count = FALSE)
    
    tree <- bubbletree$tree    
    cell_clusters <- data.frame(
        cell_id = rownames(pca_matrix),
        bubble_cluster = bubbletree$cluster
        )
    
    out <- function(name) file.path(out_dir, paste0(file_name, "_",name)) 
    
    write.csv(bubbletree$tree_meta, out("scbt_sum.csv"), row.names = FALSE)
    
    write.csv(cell_clusters, out("scbt_assign.csv"), row.names = FALSE)
    
    d <- as.data.frame(bubbletree$tree$data)
    edges <- data.frame(parent = as.integer(d$parent), child = as.integer(d$node),
                    length = as.numeric(d$branch.length), label = as.character(d$label),
                    is_tip = as.logical(d$isTip))
    write.csv(edges[edges$parent != edges$child, ], out("scbt_edges.csv"), row.names = FALSE)

    """)

    # load the exported edge list to make the initial networkx graph
    G = nx.DiGraph(name = file_obj.stem) #graph object we will be using

    # as part of the metadata, add hgvs list
    hvgs_genes = adata.var.loc[adata.var['highly_variable'], 'gene_symbols'].astype(str).tolist()
    hvgs_ensembl = adata.var_names[np.abs(adata.varm["PCs"]).sum(axis=1) > 0]
    G.graph["hvgs_names"]  = hvgs_genes
    G.graph["hvgs_ensembl"] = hvgs_ensembl

    # add edges to the graph object
    #edges_csv = f"./output/scbt_data/{file_obj.stem}_scbt_edges.csv"
    create_tree(G,f"./output/scbt_data/{file_obj.stem}_scbt_edges.csv")

    # add the clusters back to adata object for calculations
    map_bubbles(adata, f"./output/scbt_data/{file_obj.stem}_scbt_assign.csv")

    # Now that hvgs are calculated and bubbles/clusters in adata, can group
    # and calculate centroid

    agg_hvgs = sc.get.aggregate(adata[:, adata.var['highly_variable']], by = "bubbles",
                           func = "mean")
    agg_mg = sc.get.aggregate(adata, by = "bubbles", func = "mean")

    centroids = agg_hvgs.layers["mean"]
    # add hvg data per cluster to the nodes
    # also add the marker gene data per node
    for node, d in G.nodes(data=True):
        if not d.get("is_tip"):
            continue
        cluster = str(d.get("label"))
        if cluster in agg_hvgs.obs_names:
            d["hvg_mean_expr"]= agg_hvgs[cluster].layers["mean"].ravel()
        if cluster in adata.obs["bubbles"].cat.categories:
            # calculate out marker gene information
            mg_df = sc.get.rank_genes_groups_df(adata, group = cluster)
            #filter out those with high p-values and no changes
            mg_df = mg_df[(mg_df.pvals_adj <0.05) &( mg_df.logfoldchanges > 0)]
            # keep top 20
            mg_df = mg_df.sort_values("scores", ascending = False).head(20)
            # map names
            mg_df["symbol"] = mg_df["names"].map(adata.var["gene_symbol"])
            # add below
            node = cluster
            G.nodes[cluster]["marker_genes"] = mg_df["symbol"].to_list()
            G.nodes[cluster]["marker_logfc"] = mg_df["logfoldchanges"].tolist()
            G.nodes[cluster]["marker_scores"]= mg_df["scores"].tolist()
            G.nodes[cluster]["marker_padj"]= mg_df["pvals_adj"].tolist()
            # Also get the aggregation stuff just in case (idk)
            G.nodes[cluster]["marker_expr"] = agg_mg[cluster][:,mg_df["names"]].layers["mean"].ravel().tolist()

    #save graph object as a pickle
    with open(f"./output/networkx/{file_obj.stem}_nx.pkl", "wb") as f:
        pickle.dump(G, f, protocol = pickle.HIGHEST_PROTOCOL)
    #most recent type of pickle



# need to add it as not used as main. Quick information until then.

scBubbletreeToNetworkX("./output/processed_data/human_bone_marrow_hematopoieticd_processed.h5ad")






