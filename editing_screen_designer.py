"""
editing_screen_designer.py

Entry point for the pipeline. Collects results of pipeline scripts and writes to output excel workbook
"""

import sys

import pandas as pd

import config
from pipeline import (user_inputs, clinvar_searcher, gnomad_searcher, match_clinvar_and_gnomad, dna_context_extractor, be_evaluator, pe_evaluator, output_writer)


def show(df, rows=10):
    with pd.option_context("display.max_columns", None, "display.width", 220,
                           "display.max_colwidth", 70):
        print(df.head(rows))


def main():
    inputs = user_inputs.get_user_inputs()   # reads command line arguments from user
    print(f"Mode: {inputs['mode']} | gene: {inputs['gene_name']} | "
          f"disease: {inputs['disease_name']} | "
          f"n: {inputs['n']} | variant: {inputs['variant']}\n")

    try:
        clinvar_df, warnings = clinvar_searcher.search(inputs) #retrieve clinvar_searcher results for user input disease+gene
        if inputs["mode"] == "top_n":            #only for top n mode will the pipeline retrieve gnomAD data
            gnomad_df, g_warnings = gnomad_searcher.search(inputs)
            for w in g_warnings:
                print(f"Warning: {w}")
            variants, m_warnings = match_clinvar_and_gnomad.match(
                clinvar_df, gnomad_df, inputs["n"])
            warnings += m_warnings
        else:                                    #specific-variant mode uses ClinVar directly
            variants = clinvar_df
            variants.insert(0, "rank", range(1, len(variants) + 1))
        
        #extract dna content
        variants, c_warnings = dna_context_extractor.add_context(variants)
        warnings += c_warnings
        
        #evaluate for be compatibility and designs be screen
        variants, guides, b_warnings = be_evaluator.evaluate(variants)
        warnings += b_warnings
        
        #designs pe screen, based on OptiPrime software
        variants, pe_designs, p_warnings = pe_evaluator.evaluate(
            variants, skip=inputs["skip_pe"], silent=inputs["silent_edits"])
        warnings += p_warnings
    except (ValueError, RuntimeError) as err:
        sys.exit(str(err))
    
    meta = getattr(clinvar_searcher.search, "last_meta", {}) #for printing CLinVar cache date
    
    #write completed results to excel workbook
    path = output_writer.write_workbook(variants, guides, pe_designs, inputs,
                                        warnings, meta)    
    if inputs["mode"] == "specific_variant":
        bad = variants[variants["context_status"] == "error"]
        if len(bad):
            sys.exit(f"Error! DNA-context verification failed for "
                     f"{inputs['variant']}: {bad.iloc[0]['context_messages']}")
    
    #prints any warnings that were raised during the pipeline
    for w in warnings:
        print(f"Warning: {w}")
    
    #prints export directory location
    print(f"\nScreen design workbook: {path}")
    if inputs["mode"] == "top_n":
        csv = match_clinvar_and_gnomad.save_table(variants, inputs)
        print(f"Variant table (CSV): {csv}")
        
if __name__ == "__main__":
    main()