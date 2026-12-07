"""
config.py

Single home for every setting in the pipeline. Other modules import from here
and never hard-code values.
"""

import os
from pathlib import Path

import sys
print(sys.argv)

config_checked = False

# Paths
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
CACHE_DIR = DATA_DIR / "cache"            # cached ClinVar/gnomAD downloads
OUTPUT_DIR = BASE_DIR / "output"

GENOME_BUILD = "GRCh38"
GENOME_FASTA = DATA_DIR / "genome" / "hg38.fa"   # TBD (Phase III): source/format

# User input limits (Phase I)
MAX_N = 50      # hard upper limit on "top n variants"
WARN_N = 20     # n above this triggers a confirmation warning

# External data access (TBD, Phase II: all values provisional)
NCBI_EMAIL = os.environ.get("NCBI_EMAIL", "")        # set in your shell, not in code
NCBI_API_KEY = os.environ.get("NCBI_API_KEY", "")    # optional; raises rate limit
REQUEST_DELAY_SECONDS = 0.4     # pause between requests to avoid server errors
REQUEST_TIMEOUT_SECONDS = 30
MAX_RETRIES = 3
CACHE_MAX_AGE_DAYS = 30         # re-download cached database files after this

# DNA context extraction
# Base editing: variant at g3-g9 of a 20-nt protospacer plus a 3-nt PAM needs at
# most ~20 nt on one side of the variant, on either strand. 30 gives margin.
DNA_FLANK_BE = 30
DNA_FLANK_PE = 100              # TBD (Phase V): depends on the pegRNA tool

# Protospacer definition
PROTOSPACER_LENGTH = 20
PAM_LENGTH = 3
GUIDE_POSITIONS = list(range(3, 10))     # g3 through g9 (variant position in protospacer)

# Cas9 variants
#   pam:    PAM required (IUPAC; N = any base), written 5'->3' after the protospacer
#   prefix: text placed in front of the editor generation in output names
#           ("" = no prefix, e.g. plain SpCas9 editors are just "ABE8.8")
CAS_VARIANTS = {
    "SpCas9": {"pam": "NGG", "prefix": ""},
    "SpG":    {"pam": "NGN", "prefix": "SpG"},
    "SpRY":   {"pam": "NNN", "prefix": "SpRY"},
}

# Editors, one entry per editing type
#
#   generations:  editor generations currently used by the lab. One entry or
#                 several. Every generation is crossed with every compatible
#                 Cas9 variant and every guide, so ["A", "B"] makes the
#                 screen twice as large as ["A"].
#   cas_variants: Cas9 variants tested for this editing type. A guide is paired
#                 with a variant only if the guide's PAM satisfies that
#                 variant's PAM requirement (checked in be_evaluator).
#
# To change what the lab screens, edit ONLY this block.
EDITORS = {
    "ABE": {
        "generations": ["ABE8e-V106W", "ABE8.8"],
        "cas_variants": ["SpCas9", "SpG", "SpRY"],
    },
    "CBE": {
        "generations": ["CBE"],            # no specific generation in use yet
        "cas_variants": ["SpCas9", "SpG", "SpRY"],
    },
    "PE": {
        "generations": ["PE8"],
        "cas_variants": ["SpCas9"],        # SpCas9-based PE only (NGG)
    },
}

# Prime editing output (TBD, Phase V)
PE_MAX_OUTPUTS = 50     # max pegRNA/ngRNA designs reported per variant


# Config validation
def check_config():
    """Catch configuration mistakes at startup. Raises ValueError."""
    if not 1 <= WARN_N <= MAX_N:
        raise ValueError("config: need 1 <= WARN_N <= MAX_N.")
    if not all(1 <= p <= PROTOSPACER_LENGTH for p in GUIDE_POSITIONS):
        raise ValueError("config: GUIDE_POSITIONS must lie within the protospacer.")
    for name, info in CAS_VARIANTS.items():
        pam = info["pam"]
        if len(pam) != PAM_LENGTH or set(pam) - set("ACGTN"):
            raise ValueError(f"config: invalid PAM '{pam}' for {name}.")
    for etype, info in EDITORS.items():
        if not info["generations"]:
            raise ValueError(f"config: {etype} needs at least one generation.")
        if len(set(info["generations"])) != len(info["generations"]):
            raise ValueError(f"config: duplicate generation listed for {etype}.")
        unknown = set(info["cas_variants"]) - set(CAS_VARIANTS)
        if unknown:
            raise ValueError(f"config: {etype} lists unknown Cas9 variant(s): {unknown}.")


if not config_checked:
    check_config()
    config_checked = True
