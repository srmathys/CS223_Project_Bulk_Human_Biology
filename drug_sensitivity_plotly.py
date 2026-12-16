# coding:utf-8

# Authors: Carly Hilvert
# Class: CS223
# Project: Making Bulk Human Biology Computable
# Script: Drug sensitivity plotly visualization

import os
import sys
import pickle
from pathlib import Path
import networkx as nx
import numpy as np
import pandas as pd
import plotly.graph_objects as go

# Colors for the plotly
COLORS = {
    "affected":     "#D90429",  # Red
    "not_affected": "#2B6CB0",  # Blue
    "internal":     "#8D99AE",  # Gray
    "edge":         "#A0AEC0",  # Gray (tree branches)
    "bg":           "#FFFFFF",  # White (background)
    "text":         "#111111",  # Black
}

#Finds coordinates for every node from CH (minor adjustments with claude help for dendrogram -srm)
def hierarchy_pos(G, root=None, width=2.0, vert_gap=0.18):
    """Create coordinates {node: (x, y)} for a rooted directed tree.

    Dendrogram layout: every leaf tip is placed on the same horizontal line,
    evenly spaced along x; each internal node sits at its own depth and is
    centered horizontally over its children.
    """
    #locate top parents
    if root is None:
        root = [n for n, d in G.in_degree() if d == 0][0]

    # Depth of every node and number of leaves (to space the tips evenly)
    depth = {root: 0}
    stack = [root]
    while stack:
        n = stack.pop()
        for c in G.successors(n):
            depth[c] = depth[n] + 1
            stack.append(c)
    max_depth = max(depth.values())
    n_leaves = sum(1 for n in depth if G.out_degree(n) == 0)
    leaf_dx = width / max(n_leaves, 1)
    tip_y = -max_depth * vert_gap

    pos = {}
    leaf_counter = [0]

    def _recurse(node):
        children = list(G.successors(node))
        if not children:
            # Tip: evenly spaced in x, all on the same y
            pos[node] = ((leaf_counter[0] + 0.5) * leaf_dx, tip_y)
            leaf_counter[0] += 1
        else:
            for child in children:
                _recurse(child)
            xs = [pos[c][0] for c in children]
            pos[node] = ((min(xs) + max(xs)) / 2.0, -depth[node] * vert_gap)

    _recurse(root)
    return pos
# Groups nodes into affected, not affected or internal buckets
def _build_node_traces(G, pos, rf_lookup, drug, conc, visible=True):
    """Return [affected_trace, not_affected_trace, internal_trace] for one concentration."""
    grp = {
        "affected":     {"x": [], "y": [], "text": [], "size": [], "symbol": []},
        "not_affected": {"x": [], "y": [], "text": [], "size": [], "symbol": []},
        "internal":     {"x": [], "y": [], "text": [], "size": [], "symbol": []},
    }

    for node, attrs in G.nodes(data=True):
        x, y       = pos[node]
        is_tip     = attrs.get("is_tip", False)
        label      = attrs.get("label", None)
        cell_frac  = attrs.get("p", None)
        cell_count = attrs.get("cells", None)

        # Scaling bubbles by cell fraction
        marker_size = (
            max(10, min(55, cell_frac * 220))
            if (is_tip and cell_frac is not None)
            else 8
        )

        # Matches data to rf
        rf_node_id = int(label) if (is_tip and label is not None) else None
        rf_row     = rf_lookup.get(rf_node_id) if rf_node_id is not None else None

        if rf_row is not None:
            pred_ln  = rf_row["pred_lnIC50"]
            ic50     = rf_row["ic50_uM"]
            lincs    = rf_row["pred_LINCS_reversal"]
            # Look up by concentration instead of drug
            viab     = rf_row[f"viability_{conc}"]
            kill     = rf_row[f"kill_efficacy_{conc}"]
            affected = rf_row[f"affected_{conc}"]
            status   = "Affected" if affected else "Not Affected"

            cf_str = f"{cell_frac:.4f}" if cell_frac is not None else "N/A"
            cc_str = f"{cell_count:,}"  if cell_count is not None else "N/A"

            hover = (
                f"<b>Node: {label}</b><br>"
                f"Drug: <b>{drug} @ {conc} \u00b5M</b><br>"
                f"Status: <b>{status}</b><br>"
                f"Fractional Kill Efficacy: {kill:.4f}<br>"
                f"Viability: {viab:.4f}<br>"
                f"Cell Fraction: {cf_str} ({cc_str} cells)<br>"
                f"Pred LN(IC50): {pred_ln:.4f}<br>"
                f"IC50 (\u00b5M): {ic50:.4f}<br>"
                f"Pred LINCS Reversal: {lincs:.6f}"
            )
            key = "affected" if affected else "not_affected"

        # If node is internal or missing from rf model, fill with gray
        else:
            node_label_disp = str(label) if label else f"int-{node}"
            if cell_frac is not None and cell_count is not None:
                hover = (
                    f"<b>Node: {node_label_disp}</b><br>"
                    f"Type: {'Tip (no RF data)' if is_tip else 'Internal'}<br>"
                    f"Cell Fraction: {cell_frac:.4f} ({cell_count:,} cells)"
                )
            else:
                hover = f"<b>Node: {node_label_disp}</b><br>Type: Internal node"
            key = "internal"

        grp[key]["x"].append(x)
        grp[key]["y"].append(y)
        grp[key]["text"].append(hover)
        grp[key]["size"].append(marker_size)
        grp[key]["symbol"].append(
            "circle" if key != "internal" or is_tip else "circle-open"
        )
    # Placing x and y coordinates on grid
    traces = []
    for key, legend_label, color in [
        ("affected",     f"{conc} \u00b5M \u2013 Affected (Kill \u2265 50%)", COLORS["affected"]),
        ("not_affected", f"{conc} \u00b5M \u2013 Not Affected (Kill < 50%)", COLORS["not_affected"]),
        ("internal",     "Internal / No Data", COLORS["internal"]),
    ]:
        g = grp[key]
        traces.append(go.Scatter(
            x=g["x"], y=g["y"],
            mode="markers",
            marker=dict(
                size=g["size"],
                color=color,
                symbol=g["symbol"],
                line=dict(width=1.5, color="#FFFFFF"),
                opacity=0.92,
            ),
            text=g["text"],
            hovertemplate="%{text}<extra></extra>",
            name=legend_label,
            visible=visible,
            legendgroup=str(conc),
            showlegend=True,
        ))
    return traces

#Build plot and output as HTML
def generate_drug_sensitivity_plotly(
    G,
    timestamp,
    treated_sample=None,
    drug="Erlotinib",
    concentrations=None,
    nx_dir="./output/networkx",
    output_dir="./output/plotly",
    show_in_browser=False,
):
    """Build and save the interactive scBubbleTree Plotly HTML for 1 drug across multiple concentrations."""
    # commented out code not used in main pipeline -SRM
    # nx_dir = Path(nx_dir)

    # # Locate the NetworkX .pkl file
    # if treated_sample:
    #     nx_file = nx_dir / f"{treated_sample.stem}_nx.pkl"
    # else:
    #     pkl_files = sorted(nx_dir.glob("*.pkl"))
    #     if not pkl_files:
    #         sys.exit(f"Error: No .pkl files found in {nx_dir}")
    #     nx_file = pkl_files[0]
    #

    #Convert concentrations to floats
    if concentrations is None:
        concentrations = [0.1, 1.0, 10.0]
    else:
        concentrations = [float(c) for c in concentrations]

    output_filename = f"{timestamp}_{treated_sample.stem}_{drug}_dose_response.html"
    os.makedirs(output_dir, exist_ok=True)

    # Load tree and extract predictions stored on tip nodes -not needed for main -srm
    # with open(nx_file, "rb") as f:
    #     G = pickle.load(f)

    rows = []
    for node, attrs in G.nodes(data=True):
        if attrs.get("is_tip") and ("pred_lcIC50" in attrs or "pred_lnIC50" in attrs):
            ln_val = attrs.get("pred_lcIC50", attrs.get("pred_lnIC50"))
            rows.append({
                "node_id": int(attrs["label"]),
                "pred_lnIC50": float(ln_val),
                "pred_LINCS_reversal": float(attrs.get("pred_LINCS_reversal", 0.0)),
            })

    if not rows:
        sys.exit(f"Error: No tip nodes with predicted IC50 found in Graph")

    df_rf = pd.DataFrame(rows)
    df_rf["ic50_uM"] = np.exp(df_rf["pred_lnIC50"])

    # Hill equation per concentration
    for conc in concentrations:
        df_rf[f"viability_{conc}"]     = 1.0 / (1.0 + (conc / df_rf["ic50_uM"]))
        df_rf[f"kill_efficacy_{conc}"] = 1.0 - df_rf[f"viability_{conc}"]
        df_rf[f"affected_{conc}"]      = df_rf[f"kill_efficacy_{conc}"] >= 0.5

    rf_lookup = df_rf.set_index("node_id").to_dict(orient="index")

    # Creating the branches (traces)
    root_node = [n for n, d in G.in_degree() if d == 0][0]
    pos = hierarchy_pos(G, root=root_node)

# slight change from initial from CH from Claude Prompting -SRM
    edge_x, edge_y = [], []
    for u, v in G.edges():
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        # Right-angle elbow: horizontal at the parent's level, then vertical down to the child
        edge_x += [x0, x1, x1, None]
        edge_y += [y0, y0, y1, None]

    edge_trace = go.Scatter(
        x=edge_x, y=edge_y,
        mode="lines",
        line=dict(width=1.5, color=COLORS["edge"]),
        hoverinfo="none",
        showlegend=False,
        name="edges",
    )

    # Adding the bubbles over the branches
    all_traces = [edge_trace]
    for i, conc in enumerate(concentrations):
        all_traces.extend(
            _build_node_traces(G, pos, rf_lookup, drug, conc, visible=(i == 0))
        )

    # Build drop down menu
    n_per_conc = 3

    def visibility_list(active_idx):
        vis = [True]
        for c_idx in range(len(concentrations)):
            for _ in range(n_per_conc):
                vis.append(c_idx == active_idx)
        return vis

    buttons = []
    for i, conc in enumerate(concentrations):
        buttons.append(dict(
            label=f"{conc} \u00b5M",
            method="update",
            args=[
                {"visible": visibility_list(i)},
                {"title": {
                    "text": (
                        f"<b>scBubbleTree Dose Response</b>  |  "
                        f"<span style='color:#E63946'>{drug}</span> @ {conc} \u00b5M<br>"
                        f"<sup>Hill Equation (slope=1)  |  Affected = Kill Efficacy \u2265 50%</sup>"
                    ),
                    "font": {"size": 16, "color": COLORS["text"]},
                }},
            ],
        ))

    # Build Plotly figure
    first_conc = concentrations[0]
    fig = go.Figure(data=all_traces)
    fig.update_layout(
        title=dict(
            text=(
                f"<b>scBubbleTree Dose Response</b>  |  "
                f"<span style='color:#E63946'>{drug}</span> @ {first_conc} \u00b5M<br>"
                f"<sup>Hill Equation (slope=1)  |  Affected = Kill Efficacy \u2265 50%</sup>"
            ),
            font=dict(size=16, color=COLORS["text"]),
            x=0.5, xanchor="center",
        ),
        updatemenus=[dict(
            type="dropdown",
            direction="down",
            x=0.01, xanchor="left",
            y=1.12, yanchor="top",
            bgcolor="#808080",
            bordercolor="#457B9D",
            font=dict(color=COLORS["text"], size=13),
            showactive=True,
            buttons=buttons,
            pad={"r": 10, "t": 10},
        )],
        annotations=[dict(
            text=f"<b>{drug} Conc:</b>",
            x=0.01, y=1.155,
            xref="paper", yref="paper",
            showarrow=False,
            font=dict(color=COLORS["text"], size=13),
            xanchor="left",
        )],
        paper_bgcolor=COLORS["bg"],
        plot_bgcolor="#ffffff",
        xaxis=dict(showgrid=False, zeroline=False, showticklabels=False, color=COLORS["text"]),
        yaxis=dict(showgrid=False, zeroline=False, showticklabels=False, color=COLORS["text"]),
        legend=dict(
            bgcolor="#808080",
            bordercolor="#457B9D",
            borderwidth=1,
            font=dict(color=COLORS["text"], size=11),
            itemsizing="constant",
            x=1.01, y=0.98,
            xanchor="left",
        ),
        hoverlabel=dict(
            bgcolor="#ffffff",
            bordercolor="#457B9D",
            font=dict(size=12, color=COLORS["text"]),
        ),
        margin=dict(l=20, r=180, t=140, b=20),
        width=1200, height=820,
    )

    #Output html
    out_html = os.path.join(output_dir, output_filename)
    fig.write_html(out_html, include_plotlyjs="True", full_html=True)
    print(f"Saved -> {out_html}")
    if show_in_browser:
        fig.show()
    return out_html


if __name__ == "__main__":
    print("drug_sensitivity_plotly : is intended to be imported and not executed")