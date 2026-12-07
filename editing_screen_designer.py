#FILL OUT INFORMATION HEADER ONCE LIBRARIES AND DATABASES ARE FINALIZED

import sys

import pandas as pd

import config
from pipeline import user_inputs, clinvar_searcher, gnomad_searcher


def main():
    inputs = user_inputs.get_user_inputs()   # reads sys.argv
    print(f"Mode: {inputs['mode']} | gene: {inputs['gene_name']} | "
          f"disease: {inputs['disease_name']} | "
          f"n: {inputs['n']} | variant: {inputs['variant']}\n")

    try:
        clinvar_df, warnings = clinvar_searcher.search(inputs)
    except (ValueError, RuntimeError) as err:
        sys.exit(str(err))

    for w in warnings:
        print(f"Note: {w}")

    # Phase II check: look at the top of the table
    with pd.option_context("display.max_columns", None, "display.width", 200):
        print(clinvar_df.head(10))
    
    if inputs["mode"] == "top_n":
        gnomad_df, g_warnings = gnomad_searcher.search(inputs)
        for w in g_warnings:
            print(f"Warning: {w}")
        if gnomad_df is not None:
            with pd.option_context("display.max_columns", None, "display.width", 200):
                print(gnomad_df.sort_values("allele_frequency", ascending=False).head(10))

    # Next: match_clinvar_and_gnomad -> ...

    

if __name__ == "__main__":
    main()