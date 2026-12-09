"""
pipeline/user_inputs.py  (Phase I)

Parses and validates command-line arguments: disease name, gene name, and
either top n or a specific variant.
"""

import argparse
import re
import sys

from config import MAX_N, WARN_N

MODE_TOP_N = "top_n"
MODE_VARIANT = "specific_variant"

# Error messages
MSG_FORMAT = (
    "Error! Variant of interest not in correct format. Please check that "
    "input is in HGVS coding DNA notation: c.[position][reference]>[alternate], "
    "e.g., c.1168G>A (no transcript prefix). Remember to put the variant in "
    "quotes on the command line."
)
MSG_PROTEIN = (
    "Error! Variant of interest appears to be in protein notation. Please "
    "provide HGVS coding DNA notation instead: "
    "c.[position][reference]>[alternate], e.g., c.1168G>A."
)
MSG_INDEL = (
    "Error! Insertions/deletions (indels) are not accepted. Only single "
    "nucleotide variants are supported: c.[position][reference]>[alternate], "
    "e.g., c.1168G>A."
)
MSG_NONCODING = (
    "Error! Only coding region variants are accepted. Intronic variants "
    "(e.g., c.123+4A>G) and UTR variants (e.g., c.-15G>A, c.*20G>A) are "
    "not supported."
)
MSG_SAME_BASE = (
    "Error! Reference and alternate nucleotides are identical, so this is "
    "not a variant. Expected format: c.[position][reference]>[alternate]."
)
MSG_N = f"Error! n must be a whole number between 1 and {MAX_N}."

# Pure validators
def validate_text_field(raw, field_label):
    """Strip and collapse whitespace; case left alone, since ClinVar's index
    is picky and Phase II matches against it."""
    value = " ".join(raw.split())
    if not value:
        raise ValueError(f"Error! {field_label} cannot be empty.")
    return value


def validate_gene(raw):
    """Gene symbol: letters, digits, hyphens only. Normalized to uppercase."""
    value = raw.strip()
    if not value:
        raise ValueError("Error! Gene name cannot be empty.")
    if not re.fullmatch(r"[A-Za-z0-9-]+", value):
        raise ValueError(
            "Error! Gene name may only contain letters, numbers, and hyphens "
            "(e.g., ASS1).")
    return value.upper()


def validate_n(raw):
    """Returns int n, or raises. (The > WARN_N confirmation is handled
    separately in confirm_large_n.)"""
    value = raw.strip()
    if not re.fullmatch(r"\d+", value):          # rejects "", "-3", "3.5", "abc"
        raise ValueError(MSG_N)
    n = int(value)
    if not 1 <= n <= MAX_N:
        raise ValueError(MSG_N)
    return n


def validate_variant(raw):
    """Returns normalized 'c.<pos><REF>><ALT>' or raises.
    Check order: indel -> non-coding -> protein -> strict SNV format."""
    v = raw.strip().replace(" ", "")
    low = v.lower()

    # 1. Indels (dup is an insertion, so it is included)
    if re.search(r"del|ins|dup", low):
        raise ValueError(MSG_INDEL)

    # 2. Intronic / UTR: c.123+4A>G, c.123-2A>G, c.-15G>A, c.*20G>A
    if re.match(r"c\.(?:[-*]\d+|\d+[+-]\d+)", low):
        raise ValueError(MSG_NONCODING)

    # 3. Protein notation: G390R, Gly390Arg, p.G390R, p.Gly390Arg, G390*
    if re.fullmatch(r"(?:p\.)?\(?[a-z]{1,3}\d+(?:[a-z]{1,3}|\*)\)?", low):
        raise ValueError(MSG_PROTEIN)

    # 4. Normalize case (prefix lowercase, nucleotides uppercase), strict check
    if low.startswith("c."):
        v = "c." + v[2:].upper()
    if not re.fullmatch(r"c\.[1-9]\d*[ACGT]>[ACGT]", v):
        raise ValueError(MSG_FORMAT)

    if v[-3] == v[-1]:
        raise ValueError(MSG_SAME_BASE)
    return v


# Command-line layer
def build_parser():
    parser = argparse.ArgumentParser(
        prog="editing_screen_designer.py",
        description="Design a gene editor screen for pathogenic SNVs in a "
                    "monogenic disease.",
        epilog=(
            "examples:\n"
            '  python3 editing_screen_designer.py -d "citrullinemia type I" -g ASS1 -n 20\n'
            '  python3 editing_screen_designer.py -d "citrullinemia type I" -g ASS1 -v "c.1168G>A"\n'
            "\nAlways put the variant in quotes: unquoted, the shell treats '>' "
            "as output redirection and '*' as a wildcard."),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("-d", "--disease", required=True,
                        help='disease name as written in ClinVar, e.g. "citrullinemia type I"')
    parser.add_argument("-g", "--gene", required=True,
                        help="gene symbol, e.g. ASS1")

    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("-n", "--top-n", dest="n", metavar="N",
                      help=f"top N most frequent P/LP variants (1-{MAX_N})")
    mode.add_argument("-v", "--variant", metavar="VARIANT",
                      help='specific variant in HGVS coding DNA notation, e.g. "c.1168G>A"')

    parser.add_argument("-y", "--yes", action="store_true",
                        help=f"skip the confirmation prompt when N > {WARN_N}")
    parser.add_argument("--skip-pe", action="store_true",
                        help="skip prime-editing design (base-editing screen only)")
    silent = parser.add_mutually_exclusive_group()
    silent.add_argument("--silent-edits", action="store_true",
                        help="prime editing: force silent (synonymous) codon edits on")
    silent.add_argument("--no-silent-edits", action="store_true",
                        help="prime editing: correction only, no silent edits (faster)")
    return parser


def confirm_large_n(n, assume_yes=False):
    """Warn and ask for confirmation when n > WARN_N. Returns True to proceed.
    Treats a non-interactive session (no stdin) as a 'no' unless assume_yes."""
    if n <= WARN_N:
        return True
    print(f"Warning: n = {n} will generate many output sheets and a longer "
          f"run time.")
    if assume_yes:
        print("Proceeding (--yes supplied).")
        return True
    try:
        answer = input("Continue with this n? (y/n): ")
    except EOFError:
        print("\nNo interactive input available; rerun with --yes to confirm.")
        return False
    return answer.strip().lower() == "y"


def get_user_inputs(argv=None):
    """Parse and validate command-line arguments (argv=None uses sys.argv).
    Returns dict with keys: disease_name, gene_name, mode,
    n (None in variant mode), variant (None in top_n mode).
    Exits with status 2 on invalid input, status 1 if the user declines the
    large-n confirmation."""
    parser = build_parser()
    args = parser.parse_args(argv)

    try:
        disease = validate_text_field(args.disease, "Disease name")
        gene = validate_gene(args.gene)
        if args.n is not None:
            mode, n, variant = MODE_TOP_N, validate_n(args.n), None
        else:
            mode, n, variant = MODE_VARIANT, None, validate_variant(args.variant)
    except ValueError as err:
        parser.print_usage(sys.stderr)
        parser.exit(2, f"{err}\n")

    if mode == MODE_TOP_N and not confirm_large_n(n, args.yes):
        sys.exit("Aborted by user.")

    return {"disease_name": disease, "gene_name": gene,
            "mode": mode, "n": n, "variant": variant,
            "skip_pe": args.skip_pe, "silent_edits": (False if args.no_silent_edits
                             else True if args.silent_edits else None)}