#

# The linkage file that runs as part of the main
# It will take a saved object in output
import networkx as nx
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import pickle
from pathlib import Path
import rpy2.robjects as ro
from rpy2.robjects import numpy2ri, pandas2ri, default_converter
from rpy2.robjects.conversion import localconverter
from rpy2.robjects.packages import importr
from rpy2.robjects import numpy2ri, pandas2ri
from rpy2.robjects.conversion import localconverter


# Modify as necessary
FILE_PATH = './output/processed_pbmc3k.h5ad'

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


def scBubbletreeToNetworkX(file, pca_val = None):
# From the processed output file that is a .h5ad pull the requisite values
# Feed these values into scBubbleTree
    file_obj = Path(file)
    # making sure it's a file object. May need to revamp
    # allows for programattic names
    adata = ad.read_h5ad(file_obj)
# Should I do backend loading if it's rather large? probably


    if pca_val is None:
# programatically determine the optimal pca value
        pca_val = get_optimal_pcs(adata)
    if pca_val == -1:
        pca_matrix = adata.obsm['X_pca']
    else:
        pca_matrix = adata.obsm['X_pca'][:, :pca_val]

    #metadata = adata.obs['cell_type']
    samples = adata.obs_names.to_numpy().astype(str)
    # figure out which genes are the ideal marker gene cutoff
    #marker_genes = sc.get.rank_genes_groups_df(adata, group=None)
    scbt = importr('scBubbletree')
    ape = importr('ape')
    base = importr('base')

    ### import over into R
    with localconverter(default_converter + numpy2ri.converter + pandas2ri.converter):
        ro.globalenv['pca_matrix'] = pca_matrix
        ro.globalenv['samples'] = ro.StrVector(samples)

    ro.r("""
    suppressPackageStartupMessages({library(scBubbletree)})
    rownames(pca_matrix) <- samples
    bubbletree <- get_bubbletree_graph(x = pca_matrix,
                          r = 0.8,
                          algorithm = "Leiden",
                          n_start = 20,
                          iter_max = 100,
                          knn_k = 50,
                          cores = 4,
                          B = 300,
                          N_eff = 200,
                          round_digits = 1,
                          show_simple_count = FALSE)
    
    tree <- bubbletree$tree    
    cell_clusters <- data.frame(
        cell_id = rownames(pca_matrix),
        bubble_cluster = bubbletree$cluster
        )
    
    write.csv(bubbletree$tree_meta, file = "bubbletree_summary.csv", row.names = FALSE)
    
    write.csv(cell_clusters, file = "cell_bubble_assignments.csv", row.names = FALSE)
    
    d <- as.data.frame(bubbletree$tree$data)
    edges <- data.frame(parent = as.integer(d$parent), child = as.integer(d$node),
                    length = as.numeric(d$branch.length), label = as.character(d$label),
                    is_tip = as.logical(d$isTip))
    write.csv(edges[edges$parent != edges$child, ], "bubbletree_edges.csv", row.names = FALSE)

    phy <- tryCatch(ape::as.phylo(tidytree::as_tibble(d)), error = function(e) NULL)
    if (!is.null(phy)) ape::write.tree(phy, file = "bubbletree.nwk")
    """)

    # calling it dataframe for short here
    #
    # G = nx.DiGraph()
    # for _, r in df.iterrows():
    #     p, c = int(r["parent"]), int(r["child"])
    #     is_tip = bool(r["is_tip"])
    #     G.add_node(c, is_tip=is_tip, label=str(r["label"]) if is_tip else None)
    #     if p not in G:
    #         G.add_node(p, is_tip=False, label=None)
    #     w = r["length"]
    #     G.add_edge(p, c, weight=float(w) if w == w else 0.0)   # NaN -> 0.0
    #
    # with open(f'./output/{file_obj.stem}_nx.pkl', "wb") as f:
    #     pickle.dump(G,f)

# need to add it as not used as main. Quick information until then.
scBubbletreeToNetworkX(FILE_PATH)






