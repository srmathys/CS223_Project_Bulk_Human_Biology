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
FILE_PATH = './output/processed_dataset.h5ad'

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

    metadata = adata.obs['cell_type']
    cells = adata.obs_names.to_numpy().astype(str)
    # figure out which genes are the ideal marker gene cutoff
    #marker_genes = sc.get.rank_genes_groups_df(adata, group=None)
    scbt = importr('scBubbletree')
    base = importr('base')

    ### import over into R
    with localconverter(default_converter + numpy2ri.converter + pandas2ri.converter):
        ro.globalenv['pca_matrix'] = pca_matrix

    ro.r("""
    suppressPackageStartupMessages({library(scBubbletree)})
    bubbletree <- get_bubbletree_graph(x = pca_matrix,
                          r = 1,
                          algorithm = "original",
                          n_start = 20,
                          iter_max = 100,
                          knn_k = 50,
                          cores = 1,
                          B = 300,
                          N_eff = 200,
                          round_digits = 1,
                          show_simple_count = FALSE)
    """
         )
    bubbletree = ro.globalenv["bubbletree"]
    # I will update code to include relabeling Initially through help with claude :P SRM
    print(list(bubbletree.names))            # check slots in your version

    tree = bubbletree.rx2("tree")            # ape::phylo

    with localconverter(default_converter + numpy2ri.converter):
        edge    = np.asarray(ro.conversion.rpy2py(tree.rx2("edge")), dtype=int)
        lengths = np.asarray(ro.conversion.rpy2py(tree.rx2("edge.length")), dtype=float)

    tip_labels = [str(t) for t in tree.rx2("tip.label")]
    ntip  = len(tip_labels)
    nnode = int(tree.rx2("Nnode")[0])

    G = nx.DiGraph()
    for i in range(1, ntip + nnode + 1):
        is_tip = i <= ntip
        G.add_node(i, is_tip=is_tip, label=tip_labels[i - 1] if is_tip else None)

    for (parent, child), w in zip(edge, lengths):
        G.add_edge(int(parent), int(child), weight=float(w))

    with open(f'./output/{file_obj.stem}_nxdigraph.pkl') as f:
        pickle.dump(G,f)

# need to add it as not used as main. Quick information until then.
scBubbletreeToNetworkX(FILE_PATH)






