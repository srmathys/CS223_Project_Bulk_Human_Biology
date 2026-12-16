import pickle
from pathlib import Path
import networkx as nx
import pandas as pd
from one_drug_sensitivity_plotly import generate_drug_sensitivity_plotly

def run_test():
    # 1. Ensure output directories exist
    nx_dir = Path("./output/networkx")
    rf_dir = Path("./output/models")
    nx_dir.mkdir(parents=True, exist_ok=True)
    rf_dir.mkdir(parents=True, exist_ok=True)

    # 2. Build a 5-node dummy scBubbleTree (2 internal nodes, 3 tip clusters)
    G = nx.DiGraph()
    G.add_node(0, is_tip=False)
    G.add_node(1, is_tip=False)
    G.add_node(2, is_tip=True, label="1", p=0.20, cells=200)  # Highly sensitive
    G.add_node(3, is_tip=True, label="2", p=0.45, cells=450)  # Moderately sensitive
    G.add_node(4, is_tip=True, label="3", p=0.35, cells=350)  # Resistant
    G.add_edges_from([(0, 1), (0, 4), (1, 2), (1, 3)])

    nx_path = nx_dir / "test_tree.pkl"
    with open(nx_path, "wb") as f:
        pickle.dump(G, f)

    # 3. Build dummy RF predictions (.pkl DataFrame)
    # IC50 values: Node 1 = ~0.22 uM, Node 2 = ~1.65 uM, Node 3 = ~12.18 uM
    df_rf = pd.DataFrame({
        "node_id":list(range(1, 4)),
        "pred_lnIC50": [-1.5, 0.5, 2.5],
        "pred_LINCS_reversal": [-0.18, -0.05, 0.03],
    })

    rf_path = rf_dir / "test_tree.pkl"
    with open(rf_path, "wb") as f:
        pickle.dump(df_rf, f)

    # 4. Run visualization for 1 drug across 4 concentrations
    out_html = generate_drug_sensitivity_plotly(
        treated_tree="test_tree",
        drug="Erlotinib",
        concentrations=[0.1, 0.5, 2.0, 15.0],
        show_in_browser=True,
    )
    print(f"Test complete! HTML generated at: {out_html}")

if __name__ == "__main__":
    run_test()
