import math
import numpy as np
import networkx as nx
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.patches import Patch
import pickle

# To get the fractional kill efficiency
def kill_efficiency(conc, lnIC50):
    # conc in uM and lnIC50 is also in uM
    ic50 = np.exp(lnIC50)
    # Using a Hill value of 1 for this calculation
    viability = 1.0/(1.0+(conc/ic50))
    kill_efficiency = 1.0-viability
    return kill_efficiency



# rewrite this a little bit. Or at least this is a good start
# made entirely through claude prompting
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
     max_depth = max(depth.values())
     bottom = -max_depth * y_step  # y of the shared tip row

     pos, x = {}, 0.0
     prev_r = None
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
     plt.show()

def drug_dosed_graph(
        drug_name: str,
        concentration_uM: float,
        G: nx.Graph
) -> nx.Graph:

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


with open("./output/predictions/human_bone_marrow_hematopoieticd_20261213-2155_nx.pkl", "rb") as f:
     G = pickle.load(f)
# testing
G = drug_dosed_graph("Erlotinib",10,G)

bt_graph(G) # root


