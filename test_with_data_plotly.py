from drug_sensitivity_plotly import generate_drug_sensitivity_plotly

def run_test():
    out_html = generate_drug_sensitivity_plotly(
        treated_tree="human_bone_marrow_hematopoieticd_20261213-2055_nx",  # No .pkl extension!
        drug="Erlotinib",
        concentrations=[0.1, 0.5, 2.0, 15.0],
        show_in_browser=True,
    )
    print(f"Test complete! HTML generated at: {out_html}")

if __name__ == "__main__":
    run_test()