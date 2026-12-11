import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import pickle
import mygene

# rewrite this a little bit. Or at least this is a good start
#made entirely through claude prompting
def bt_graph(graph):
     root = next(n for n in G if G.in_degree(n) == 0)
     tips = [n for n in G if G.out_degree(n) == 0]
     tipset = set(tips)

     # Radius in data units: area proportional to cell count
     counts = {n: G.nodes[n].get("p", 0) for n in tips}
     max_r, gap, y_step = 0.5, 0.15, 1.5
     radius = {n: max_r * (counts[n] / max(counts.values())) ** 0.5 for n in tips}

     # Layout: tips spaced by their own radii, parents centered over children
     depth = nx.single_source_shortest_path_length(G, root)
     pos, x = {}, 0.0
     prev_r = None
     for n in (n for n in nx.dfs_preorder_nodes(G, root) if n in tipset):
          if prev_r is not None:
               x += prev_r + radius[n] + gap
          pos[n] = (x, -depth[n] * y_step)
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

     for n in tips:
          ax.add_patch(Circle(pos[n], radius[n], fc="tab:blue", ec="black", lw=0.5, alpha=0.85, zorder=2))
          ax.text(pos[n][0], pos[n][1] - radius[n] - 0.1, G.nodes[n].get("label", n),
                  ha="center", va="top", fontsize=8)

     ax.set_aspect("equal")
     ax.autoscale_view()
     ax.margins(0.08)
     ax.axis("off")
     plt.show()

def id_to_symbol(list):
     mgene = mygene.MyGeneInfo()
     result = mgene.querymany(
        list,
        scopes = ["entrezgene", "ensembl.gene"],
        fields ="symbol",
        species = "human",
         size = 1
    )
     best = {}
     for item in result:
          q = str(item["query"])
          if q not in best:
               best[q] = item.get("symbol")

     return [best.get(str(i)) or i for i in list]

with open("./output/networkx/644d2ec8-d99c-4571-a94a-0f89cb33b251_init_processed_nx.pkl", "rb") as f:
     G = pickle.load(f)


# Basic summary
print(G)                                   # type, node and edge counts
print(G.number_of_nodes(), G.number_of_edges())
print(G.nodes())

# Is it a proper tree?
print(nx.is_directed_acyclic_graph(G))     # no cycles
print(nx.is_arborescence(G))               # rooted tree, edges parent -> child
print([n for n in G if G.in_degree(n) == 0]) # root
 # roots (should be exactly 1)

# Tips
cols = {}
tips = [n for n in G if G.out_degree(n) == 0]
genes = G.graph["hvgs_ensembl"]
symbols = id_to_symbol(genes)
for tip in tips:
     cols[tip]= G.nodes[tip]["hvg_mean_expr"]
df = pd.DataFrame(cols,index = symbols)
df.to_csv("./output/test_centroid.csv")

