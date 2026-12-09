"""
config.py

Centra location of user-adjustable pipeline variables. Other modules import variables from here.
"""

import os
from pathlib import Path

config_checked = False

# File paths and reference data
# For grader evaluation: all data lives in ~/P00_Final_Project_Data. 
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = Path(os.environ.get(
    "EDITING_SCREEN_DATA_DIR",
    Path.home() / "P00_Final_Project_Data",
)).expanduser().resolve()
CACHE_DIR = DATA_DIR / "cache"            # cached ClinVar/gnomAD downloads
OUTPUT_DIR = DATA_DIR / "output"          # File for storing pipeline-created excel sheets

GENOME_BUILD = "GRCh38"
GENOME_FASTA = DATA_DIR / "genome" / "hg38.fa.gz" #genome build. BGZF-compressed via make_bgzf_genome.py  
REFSEQ_ANNOTATION = DATA_DIR / "genome" / "ncbiRefSeq.txt.gz" #UCSC genePred table

SPLICE_WINDOW = 3 #flags variants within this many bases of an exon-exon junction

# User input limits
MAX_N = 50      # hard upper limit on "top n variants"
WARN_N = 20     # n above this triggers a confirmation warning

# External data access
USER_AGENT = "EditingScreenDesigner/1.0 (academic research project)"

REQUEST_TIMEOUT_SECONDS = 30
MAX_RETRIES = 3                  # maximum retries use exponential backoff (2, 4, 8 s)
CACHE_MAX_AGE_DAYS = 30          # gnomAD cache (ClinVar uses the HEAD check)
AF_SIG_FIGS = 2                  # allele frequencies are rounded to this many sig figs so
                                 # near-ties fall through to ClinVar submitters
GNOMAD_FILL_MISSING_AN = True    # fill a missing exome/genome AN with the gene's
                                 # median for that callset (see gnomad_searcher)

# ClinVar bulk file data
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
CLINVAR_RAW_PATH = CACHE_DIR / "variant_summary.txt.gz"   # temporary download source file. deleted after processing
CLINVAR_SLIM_PATH = CACHE_DIR / "clinvar_slim.tsv.gz" #reduced dataset used for rest of pipeline
CLINVAR_META_PATH = CACHE_DIR / "clinvar_meta.json" #metadata used to check cache date
CLINVAR_KEEP_RAW = False         # Set True to keep original variant_summary.txt.gz download
CLINVAR_CHUNK_ROWS = 200_000     #rows processed at a time to preserve memory
CLINVAR_CLASSIFICATIONS = [      # ClinicalSignificance values counted as P/LP
    "Pathogenic",
    "Likely pathogenic",
    "Pathogenic/Likely pathogenic",
]

# gnomAD GraphQL API
GNOMAD_API_URL = "https://gnomad.broadinstitute.org/api"
GNOMAD_DATASET = "gnomad_r4"

# DNA context extraction
DNA_FLANK_BE = 30       #number of bases on either side of variant extracted from genome
                        #for be screen design
DNA_FLANK_PE = 100      #number of bases on either side of variant extracted from genome
                        #for pe screen design     

# Protospacer definition
PROTOSPACER_LENGTH = 20     
PAM_LENGTH = 3
GUIDE_POSITIONS = list(range(3, 10))     # g3 through g9 (variant position in protospacer)

# Cas9 variants
#   pam:    PAM required for each Cas9 variant (N = any base), written 5'->3' after the protospacer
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
# To change what editors the lab screens, edit this block.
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

# Prime editing via local OptiPrime
# The tool lives outside the repo (see README for how to rebuild it).
PE_MAX_OUTPUTS = 50     # max pegRNA designs reported per variant
OPTIPRIME_SRC = DATA_DIR / "tools" / "optiprime-src"
OPTIPRIME_PYTHON = DATA_DIR / "tools" / "optiprime-env" / "bin" / "python"
OPTIPRIME_TIMEOUT_SECONDS = 3600

#Additional PE settings used by OptiPrime
PE_PAD_UPSTREAM = 4              # bases before the protospacer (required by OptiPrime)
PE_DOWNSTREAM_AFTER_PAM = 60     # bases after the PAM; must exceed the longest RTT
PE_MIN_NICK_TO_EDIT = 1          # 1 = edit is the first base after the nick
PE_MAX_NICK_TO_EDIT = 20         # Longest allowed nick-to-edit distance
PE_MAX_PER_PROTOSPACER = 10      # pegRNAs kept per protospacer (diversity)
PE_MAX_VARIANTS = 10             # top-n mode: only the first K variants get PE
PE_SECONDS_PER_JOB = 60          # only used for the time estimate that is printed
OPTIPRIME_CACHE_TAG = "optiprime-2026-07-04-PE2-v2"   # change to invalidate cached results 

#Silent edit settings for PE screen
PE_SILENT_EDITS = True          
PE_SILENT_MAX_CODONS = 4         # maxium number of codons considered
PE_SILENT_MAX_OPTIONS = 4        # per codon, including the unchanged codon
PE_SILENT_MAX_COMBOS = 64        # maximum number of combos considered per screen
PE_SILENT_MAX_DISTANCE = 20      # codons must end within this many bases after the nick
PE_SECONDS_PER_JOB_SILENT = 190  # measured 9m20 seconds for 3 jobs

#output
SUMMARY_SHEET = "Summary"
RUN_INFO_SHEET = "Run info"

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
    if AF_SIG_FIGS < 1:
        raise ValueError("config: AF_SIG_FIGS must be at least 1.")
    if DNA_FLANK_PE < DNA_FLANK_BE:
        raise ValueError("config: DNA_FLANK_PE must be >= DNA_FLANK_BE.")
    if DNA_FLANK_BE < PROTOSPACER_LENGTH + PAM_LENGTH - 1:
        raise ValueError("config: DNA_FLANK_BE must be at least "
                         "PROTOSPACER_LENGTH + PAM_LENGTH - 1.") 
    if SPLICE_WINDOW < 1:
        raise ValueError("config: SPLICE_WINDOW must be at least 1.")
    if EDITORS["PE"]["cas_variants"] != ["SpCas9"]:
        raise ValueError("config: OptiPrime designs SpCas9 (NGG) pegRNAs only.")
    if not 1 <= PE_MIN_NICK_TO_EDIT <= PE_MAX_NICK_TO_EDIT:
        raise ValueError("config: need 1 <= PE_MIN_NICK_TO_EDIT <= PE_MAX_NICK_TO_EDIT.")
    if DNA_FLANK_PE < max(PE_MAX_NICK_TO_EDIT + PE_PAD_UPSTREAM + PROTOSPACER_LENGTH,
                          PE_DOWNSTREAM_AFTER_PAM + PAM_LENGTH + 3):
        raise ValueError("config: DNA_FLANK_PE is too small for the prime-editing window.")
    if PE_MAX_PER_PROTOSPACER < 1 or PE_MAX_VARIANTS < 1:
        raise ValueError("config: PE_MAX_PER_PROTOSPACER and PE_MAX_VARIANTS must be >= 1.")
    if min(PE_SILENT_MAX_CODONS, PE_SILENT_MAX_OPTIONS, PE_SILENT_MAX_COMBOS,
           PE_SILENT_MAX_DISTANCE) < 1:
        raise ValueError("config: PE_SILENT_* limits must be >= 1.")
if not config_checked:
    check_config()
    config_checked = True
