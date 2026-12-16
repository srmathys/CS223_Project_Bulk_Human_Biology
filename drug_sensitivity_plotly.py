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

#Finds coordinates for every node
def hierarchy_pos(G, root=None, width=2.0, vert_gap=0.18):
    """Create coordinates {node: (x, y)} for a rooted directed tree."""
    #locate top parents
    if root is None:
        root = [n for n, d in G.in_degree() if d == 0][0]

    #
    def _recurse(node, left, right, depth, pos):
        pos[node] = ((left + right) / 2.0, -depth * vert_gap)
        children = list(G.successors(node))
        if children:
            dx = (right - left) / len(children)
            for i, child in enumerate(children):
                _recurse(child, left + i * dx, left + (i + 1) * dx, depth + 1, pos)

    pos = {}
    _recurse(root, 0, width, 0, pos)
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
    treated_tree=None,
    drug="Erlotinib",
    concentrations=None,
    nx_dir="./output/networkx",
    rf_dir="./output/models",
    output_dir="./output/plotly",
    show_in_browser=False,
):
    """Build and save the interactive scBubbleTree Plotly HTML for 1 drug across multiple concentrations."""
    nx_dir = Path(nx_dir)
    rf_dir = Path(rf_dir)

    # Locate the NetworkX .pkl file
    if treated_tree:
        nx_file = nx_dir / f"{treated_tree}.pkl"
    else:
        pkl_files = sorted(nx_dir.glob("*.pkl"))
        if not pkl_files:
            sys.exit(f"Error: No .pkl files found in {nx_dir}")
        nx_file = pkl_files[0]

    # Locate matching random forest predictions .pkl file
    rf_file = rf_dir / f"{nx_file.stem}.pkl"
    if not rf_file.exists():
        pkl_rf_files = sorted(rf_dir.glob("*.pkl"))
        if not pkl_rf_files:
            sys.exit(f"Error: No RF .pkl files found in {rf_dir}")
        rf_file = pkl_rf_files[0]

    #Convert concentrations to floats
    if concentrations is None:
        concentrations = [0.1, 1.0, 10.0]
    else:
        concentrations = [float(c) for c in concentrations]

    output_filename = f"{nx_file.stem}_{drug}_dose_response.html"
    os.makedirs(output_dir, exist_ok=True)

    # Load NetworkX and RF predictions from .pkl
    with open(nx_file, "rb") as f:
        G = pickle.load(f)

    with open(rf_file, "rb") as f:
        rf_obj = pickle.load(f)

    # Convert to df if stored as a dict/list or use directly if already a df
    df_rf = rf_obj if isinstance(rf_obj, pd.DataFrame) else pd.DataFrame(rf_obj)


    # Convert IC50 representations
    if "pred_lnIC50" in df_rf.columns and "ic50_uM" not in df_rf.columns:
        df_rf["ic50_uM"] = np.exp(df_rf["pred_lnIC50"])
    elif "ic50_uM" in df_rf.columns and "pred_lnIC50" not in df_rf.columns:
        df_rf["pred_lnIC50"] = np.log(df_rf["ic50_uM"])

    # Hill equation per concentration
    for conc in concentrations:
        df_rf[f"viability_{conc}"]     = 1.0 / (1.0 + (conc / df_rf["ic50_uM"]))
        df_rf[f"kill_efficacy_{conc}"] = 1.0 - df_rf[f"viability_{conc}"]
        df_rf[f"affected_{conc}"]      = df_rf[f"kill_efficacy_{conc}"] >= 0.5

    rf_lookup = df_rf.set_index("node_id").to_dict(orient="index")

    # Creating the branches (traces)
    root_node = [n for n, d in G.in_degree() if d == 0][0]
    pos = hierarchy_pos(G, root=root_node)

    edge_x, edge_y = [], []
    for u, v in G.edges():
        x0, y0 = pos[u]
        x1, y1 = pos[v]
        edge_x += [x0, x1, None]
        edge_y += [y0, y1, None]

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
    fig.write_html(out_html, include_plotlyjs="cdn", full_html=True)
    print(f"Saved -> {out_html}")
    if show_in_browser:
        fig.show()
    return out_html


# if __name__ == "__main__":
#     generate_drug_sensitivity_plotly(show_in_browser=True)
