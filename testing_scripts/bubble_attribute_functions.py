"""
Author: Anjali Chauhan and Carly Hilvert
Class: CS223
Project: Making Bulk Human Biology Computable

Reusable functions for exporting terminal-bubble attributes from a
NetworkX graph created by scBubbleTree.
"""

from pathlib import Path
import pickle
import pandas as pd


def is_terminal_node(graph, node, attributes):
    """Return True when a node represents a terminal bubble."""
    if "is_tip" in attributes:
        return bool(attributes["is_tip"])

    return graph.out_degree(node) == 0


def get_cell_count(value):
    """Convert a cell attribute into a numeric cell count."""
    if value is None:
        return None

    if isinstance(value, (list, tuple, set)):
        return len(value)

    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def export_bubble_attributes(graph, output_prefix):
    """
    Export terminal-bubble summaries, centroid expression, markers,
    and complete graph edges.
    """

    output_prefix = Path(output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)

    hvg_names = list(
        graph.graph.get("hvgs_names")
        or graph.graph.get("hvgs_ensembl", [])
    )

    bubble_rows = []
    centroid_rows = []
    marker_rows = []

    for node, attributes in graph.nodes(data=True):
        if not is_terminal_node(graph, node, attributes):
            continue

        label = attributes.get("label", node)

        bubble_rows.append(
            {
                "node_id": node,
                "label": label,
                "cell_count": get_cell_count(
                    attributes.get("cells")
                ),
                "cell_fraction": attributes.get("p"),
            }
        )

        centroid = attributes.get("hvg_mean_expr")

        if centroid is not None:
            for gene, expression in zip(
                hvg_names,
                list(centroid),
            ):
                centroid_rows.append(
                    {
                        "node_id": node,
                        "label": label,
                        "gene": gene,
                        "mean_expression": expression,
                    }
                )

        markers = attributes.get("marker_genes", [])

        if isinstance(markers, pd.DataFrame):
            marker_table = markers.copy()
            marker_table.insert(0, "node_id", node)
            marker_table.insert(1, "label", label)
            marker_table.to_csv(
                f"{output_prefix}_markers.csv",
                mode="a",
                header=not Path(
                    f"{output_prefix}_markers.csv"
                ).exists(),
                index=False,
            )

        elif isinstance(markers, dict):
            for name, value in markers.items():
                marker_rows.append(
                    {
                        "node_id": node,
                        "label": label,
                        "marker_field": name,
                        "marker_value": value,
                    }
                )

        else:
            for rank, marker in enumerate(
                list(markers),
                start=1,
            ):
                marker_rows.append(
                    {
                        "node_id": node,
                        "label": label,
                        "marker_field": "marker_gene",
                        "marker_value": marker,
                        "rank": rank,
                    }
                )

    pd.DataFrame(bubble_rows).to_csv(
        f"{output_prefix}_terminal_bubbles.csv",
        index=False,
    )

    pd.DataFrame(centroid_rows).to_csv(
        f"{output_prefix}_hvg_centroids.csv",
        index=False,
    )

    if marker_rows:
        pd.DataFrame(marker_rows).to_csv(
            f"{output_prefix}_markers.csv",
            mode="a",
            header=not Path(
                f"{output_prefix}_markers.csv"
            ).exists(),
            index=False,
        )

    edge_rows = [
        {
            "parent": parent,
            "child": child,
            "weight": data.get("weight"),
            "length": data.get("length"),
        }
        for parent, child, data in graph.edges(data=True)
    ]

    pd.DataFrame(edge_rows).to_csv(
        f"{output_prefix}_edges.csv",
        index=False,
    )

    return {
        "terminal_bubbles": len(bubble_rows),
        "centroid_rows": len(centroid_rows),
        "output_prefix": str(output_prefix),
    }


def run_bubble_attribute_export(
    graph_file,
    output_directory="output/networkx_exports",
):
    """
    Load a Sharon NetworkX pickle and export its bubble attributes.
    """

    graph_file = Path(graph_file)
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)

    if not graph_file.exists():
        raise FileNotFoundError(
            f"Graph file was not found: {graph_file}"
        )

    with graph_file.open("rb") as file:
        graph = pickle.load(file)

    output_prefix = output_directory / graph_file.stem

    return export_bubble_attributes(
        graph,
        output_prefix,
    )
