"""
Author: Anjali Chauhan and Carly Hilvert
Class: CS223
Project: Making Bulk Human Biology Computable

Export terminal-bubble attributes from Sharon's NetworkX graph.

This script reads an existing NetworkX pickle and exports:
1. Terminal-bubble summary information
2. HVG centroid expression values
3. Marker-gene information
4. Graph edge information

It does not rerun QC, PCA, scBubbleTree, or marker analysis.
"""

from pathlib import Path
import pickle
import pandas as pd


# Change this input path if needed.
INPUT_GRAPH = Path(
    "output/networkx/644d2ec8-d99c-4571-a94a-0f89cb33b251_init_processed_nx.pkl"
)

OUTPUT_DIR = Path("output/networkx_exports")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


def is_terminal_node(graph, node, attributes):
    """Identify terminal bubbles using Sharon's is_tip attribute."""
    if "is_tip" in attributes:
        return bool(attributes["is_tip"])

    # Fallback: a terminal node has no children.
    return graph.out_degree(node) == 0


def get_cell_count(value):
    """Convert the graph cell attribute into a numeric cell count."""
    if value is None:
        return None

    if isinstance(value, (list, tuple, set)):
        return len(value)

    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def export_graph_attributes(graph, output_prefix):
    """Export terminal-bubble attributes and graph edges."""

    hvg_names = list(
        graph.graph.get("hvgs_names")
        or graph.graph.get("hvgs_ensembl", [])
    )
    node_rows = []
    centroid_rows = []
    marker_rows = []

    for node, attributes in graph.nodes(data=True):
        if not is_terminal_node(graph, node, attributes):
            continue

        label = attributes.get("label", node)
        cell_count = get_cell_count(attributes.get("cells"))

        node_rows.append(
            {
                "node_id": node,
                "label": label,
                "is_terminal": True,
                "cell_count": cell_count,
                "cell_fraction": attributes.get("p"),
            }
        )

        # Export HVG centroid expression.
        centroid = attributes.get("hvg_mean_expr")

        if centroid is not None and hvg_names:
            centroid_values = list(centroid)

            for gene, expression in zip(hvg_names, centroid_values):
                centroid_rows.append(
                    {
                        "node_id": node,
                        "label": label,
                        "gene": gene,
                        "mean_expression": expression,
                    }
                )

        # Export marker genes and any attached marker statistics.
        markers = attributes.get("marker_genes", [])

        if isinstance(markers, pd.DataFrame):
            marker_table = markers.copy()

            for column in marker_table.columns:
                for value in marker_table[column].tolist():
                    marker_rows.append(
                        {
                            "node_id": node,
                            "label": label,
                            "marker_field": column,
                            "marker_value": value,
                        }
                    )

        elif isinstance(markers, dict):
            for marker_name, marker_value in markers.items():
                marker_rows.append(
                    {
                        "node_id": node,
                        "label": label,
                        "marker_field": marker_name,
                        "marker_value": marker_value,
                    }
                )

        else:
            for rank, marker in enumerate(list(markers), start=1):
                marker_rows.append(
                    {
                        "node_id": node,
                        "label": label,
                        "marker_field": "marker_gene",
                        "marker_value": marker,
                        "rank": rank,
                    }
                )

    # Export terminal-bubble metadata.
    pd.DataFrame(node_rows).to_csv(
        f"{output_prefix}_terminal_bubbles.csv",
        index=False,
    )

    # Export centroid expression in long format.
    pd.DataFrame(centroid_rows).to_csv(
        f"{output_prefix}_hvg_centroids.csv",
        index=False,
    )

    # Export marker information.
    pd.DataFrame(marker_rows).to_csv(
        f"{output_prefix}_markers.csv",
        index=False,
    )

    # Export the complete graph structure, including midpoint nodes.
    edge_rows = []

    for parent, child, edge_attributes in graph.edges(data=True):
        edge_rows.append(
            {
                "parent": parent,
                "child": child,
                "weight": edge_attributes.get("weight"),
                "length": edge_attributes.get("length"),
            }
        )

    pd.DataFrame(edge_rows).to_csv(
        f"{output_prefix}_edges.csv",
        index=False,
    )

    print(f"Exported terminal bubbles: {len(node_rows)}")
    print(f"Exported centroid rows: {len(centroid_rows)}")
    print(f"Exported marker rows: {len(marker_rows)}")
    print(f"Saved files with prefix: {output_prefix}")


def main():
    """Load Sharon's graph and export its stored attributes."""

    if not INPUT_GRAPH.exists():
        raise FileNotFoundError(
            f"Graph file was not found: {INPUT_GRAPH}"
        )

    print(f"Reading graph: {INPUT_GRAPH}")

    with INPUT_GRAPH.open("rb") as file:
        graph = pickle.load(file)

    output_prefix = OUTPUT_DIR / INPUT_GRAPH.stem

    export_graph_attributes(graph, output_prefix)

    print("Bubble attribute export complete.")


if __name__ == "__main__":
    main()
