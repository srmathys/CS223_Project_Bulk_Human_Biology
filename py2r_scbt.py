# coding: utf-8
# Author: Sharon Mathys
# Class: CS 223
# Project: Make Human Biology Computable
# Script: It will take the processed data file in output
# run scBubbletree and save the information as csv files

import anndata as ad
import numpy as np
import scanpy as sc
from pathlib import Path
import rpy2.robjects as ro
from rpy2.robjects import default_converter, numpy2ri, pandas2ri
from rpy2.robjects.packages import importr
from rpy2.robjects.conversion import localconverter


# Tries to use the least PCs as necessary for processing time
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


def scbt(file, pca_val=None):
    # From the processed output file that is a .h5ad pull the requisite values
    # Feed these values into scBubbleTree
    if isinstance(file, Path):
        file_obj = file
    else:
        file_obj = Path(file)
    # making sure it's a file object. May need to revamp
    # allows for programmatic names
    pro_path = Path(f"./output/processed/{file_obj.stem}_processed.h5ad")
    adata = ad.read_h5ad(pro_path)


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

    ### import over into R
    with localconverter(default_converter + numpy2ri.converter + pandas2ri.converter):
        ro.globalenv['pca_matrix'] = pca_matrix
        ro.globalenv['samples'] = ro.StrVector(samples)
        ro.globalenv['file_name']= ro.StrVector([file_obj.stem]) #to get the names labeled
        ro.globalenv["out_dir"]= ro.StrVector(['./output/scbt']) #specify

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
    print("Writing out scbubbletree exports: summaries, assignments, edges")
    write.csv(bubbletree$tree_meta, out("scbt_sum.csv"), row.names = FALSE)
    
    write.csv(cell_clusters, out("scbt_assign.csv"), row.names = FALSE)
    
    d <- as.data.frame(bubbletree$tree$data)
    edges <- data.frame(parent = as.integer(d$parent), child = as.integer(d$node),
                    length = as.numeric(d$branch.length), label = as.character(d$label),
                    is_tip = as.logical(d$isTip))
    
    write.csv(edges[edges$parent != edges$child, ], out("scbt_edges.csv"), row.names = FALSE)

    """)


if __name__ == "__main__":
    print("py2r_scbt : is intended to be imported and not executed")




