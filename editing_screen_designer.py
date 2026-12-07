#FILL OUT INFORMATION HEADER ONCE LIBRARIES AND DATABASES ARE FINALIZED

import sys
import pandas as pd
import config
from pipeline import (user_inputs, clinvar_searcher, gnomad_searcher, match_clinvar_and_gnomad)

def show(df, rows=10):
    with pd.option_context("display.max_columns", None, "display.width", 220):
        print(df.head(rows))

def main():
    inputs = user_inputs.get_user_inputs()   # reads sys.argv
    print(f"Mode: {inputs['mode']} | gene: {inputs['gene_name']} | "
          f"disease: {inputs['disease_name']} | "
          f"n: {inputs['n']} | variant: {inputs['variant']}\n")

    try:
        clinvar_df, warnings = clinvar_searcher.search(inputs)
        if inputs["mode"] == "top_n":
            gnomad_df, g_warnings = gnomad_searcher.search(inputs)
            for w in g_warnings:
                print(f"Warning: {w}")
            variants, m_warnings = match_clinvar_and_gnomad.match(
                clinvar_df, gnomad_df, inputs["n"])
            warnings += m_warnings
        else:
            variants = clinvar_df
    except (ValueError, RuntimeError) as err:
        sys.exit(str(err))

    for w in warnings:
        print(f"Note: {w}")

    print()
    show(variants, rows=inputs["n"] or 10)
    if inputs["mode"] == "top_n":
        path = match_clinvar_and_gnomad.save_table(variants, inputs)
        print(f"\nSaved {len(variants)} variants to {path}")

    # Next: dna_context_extractor -> be_evaluator / pe_evaluator -> output_writer

    
if __name__ == "__main__":
    main()