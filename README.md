# BIOM5350-Final-Project
Author: Brigid Millette

Repo URL: git@github.com:Brigid-Millette/BIOM5350-Final-Project.git

A command-line pipeline for BIOM5350 final project: next generation gene editing screen design pipeline.

Takes a disease and a gene name and designs base editing (BE) and prime editing (PE) screen in one of two user-selected ways:
- Top-n variants: uses gnomAD ranking of allele frequency to find the top "n" (user defined) most common single nucleotide variants (SNVs) and designs a BE and PE screen for each
- User-defined variant: designs BE and PE screen for one variant the user supplies in HGVS coding-DNA notation (ex: c.1624G&gt;T

The primary output of the pipeline is an Excel workbook with one BE sheet and one PE sheet per variant

## **Content**

1. Quick Start Guide (GRADERS SEE HERE)
2. Inputs/Flags
3. Directory Layout
4. Flow of information in the pipeline
5. Set up from scratch
6. Configuration Parameters
7. Tests
8. Data Sources and External Tools

## 1\. Quick Start Guide

When run from the home/ folder of my CoCalc project, required data and external tools should already be built (reference genome, annotations, caches, output folder, external PE tool, OptiPrime). Execute the following from a terminal within CoCalc:

```
git clone git@github.com:Brigid-Millette/BIOM5350-Final-Project.git

source ~/venv/bin/activate                        # pipeline environment

cd ~/BIOM5350-Final-Project     # run from the repository root

python3 editing_screen_designer.py -d "citrullinemia type I" -g ASS1 -v "c.1168G>A"
```

This should create an identical excel workbook in: ~//home/user/P00_Final_Project_Data/output.

The cache for this job should already exist within my CoCalc environment and therefore not take long to run. However, if this fails for some reason, be warned that the run could take ~30 minutes. This is expected.

If venv does not exist on your end, create it with python3 -m venv ~/venv && source ~/venv/bin/activate && pip install -r requirements.txt. Then run the commands as above. Since data for ASS1 is cached (gnomAD, ClinVar, and this variant run within OptiPrime), the run should be short. Runs using a new gene, disease, and/or variant can take longer.

## 2\. Inputs/Flags

Required:

"-d", "--disease" : disease name as written in ClinVar, e.g. "citrullinemia type I"

"-g", "--gene":  gene symbol, e.g. ASS1

"-n", "--top-n": top N most frequent P/LP variants

"-v", "--variant": specific variant in HGVS coding DNA notation, e.g. "c.1168G&gt;A"

Note: -n and -v are mutually exclusive

Optional:

"-y", "--yes": skip the confirmation prompt when N &gt; {WARN_N}

"--skip-pe": skip prime-editing design (base-editing screen only)

"--silent-edits": prime editing: force silent (synonymous) codon edits on

"--no-silent-edits": prime editing: correction only, no silent edits (faster)

Note: --silent-edits and --no-silent-edits are mutually exclusive

## 3\. Directory Layout



```
/home/user/

├── venv/                                   # pipeline environment, not in git

│

├── BIOM5350-Final-Project/         # this repository

│       └── editing_screen_designer.py      # entry point for pipeline

│       ├── config.py                       # adjustable settings  ~/P00_Final_Project_Data

│       ├── requirements.txt                # pandas, numpy, pyfaidx, biopython, chex, openpyxl

│       ├── requirements-dev.txt            # pytest

│       ├── pytest.ini

│       ├── README.md

│       ├── pipeline/

│       │   ├── __init__.py

│       │   ├── user_inputs.py              # CLI parsing and validation

│       │   ├── clinvar_searcher.py         # queries ClinVar, creates cache of latest variant list, P/LP search

│       │   ├── gnomad_searcher.py          # gnomAD API query, caches per-gene queries, allele frequency calculation

│       │   ├── match_clinvar_and_gnomad.py           # coordinate join, tiered ranking

│       │   ├── dna_context_extractor.py    # uses hg38 genome build for variant(s) dna context: strand, splice flag

│       │   ├── be_evaluator.py             # designs base editing screen (editor type, guide RNAs)

│       │   ├── pe_evaluator.py             # local run of OptiPrime, pegRNA designer tool. caches variant runs to save run time 

│       │   └── output_writer.py            # writes be and pe screen parameters to Excel in human-readable way

│       ├── tools/

│       │   ├── images_for_github           # folder of images for the README

│       │   └── make_bgzf_genome.py         # converts UCSC genome to BGZF, readable by pyfai

│       └── tests/

│           ├── test_*.py                   # one test file per pipeline module

│           └── cases/                      # JSON test cases

│

└── P00_Final_Project_Data/                 # instructor data folder; not in git

├── README.txt, DUE_DATE.txt            # instructor files; leave alone

├── cache/

│   ├── clinvar_slim.tsv.gz             # built from ClinVar queary

│   ├── clinvar_meta.json               # source file date

│   ├── gnomad_gnomad_r4_<GENE>.json    # one per gene queried

│   └── optiprime/<hash>.tsv.gz         # cached pegRNA results

├── genome/

│   ├── hg38.fa.gz                      # BGZF-compressed

│   ├── hg38.fa.gz.fai, hg38.fa.gz.gzi  # indexes (auto-built by pyfaidx)

│   └── ncbiRefSeq.txt.gz               # RefSeq genePred annotation

├── tools/

│   ├── optiprime-src/                  # cloned OptiPrime repo

│   └── optiprime-env/                  # uv-built Python 3.12 environment

└── output/                             # the display items (.xlsx, .csv)
```

## 4\. Flow of information in the pipeline

## <img src="tools/images_for_github/flowchart.png" alt="flowchart" width="500">

## 5\. Set up from scratch

If building from scratch without pre-existing genome build, OptiPrime build, etc, follow these steps:

###### 5.1: Environment setup

```
git clone git@github.com:Brigid-Millette/BIOM5350-Final-Project.git

cd ~/BIOM5350-Final-Project

python3 -m venv ~/venv && source ~/venv/bin/activate 

pip install --no-cache-dir -r requirements.txt -r requirements-dev.txt

mkdir -p ~/P00_Final_Project_Data
```

###### 5.2: Reference Genome (NEVER STORE UNCOMPRESSED) and Annotations

```
mkdir -p ~/P00_Final_Project_Data/genome

cd ~/P00_Final_Project_Data/genome

curl -s https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | gunzip -c | \

python3 tools/make_bgzf_genome.py ~/P00_Final_Project_Data/genome/hg38_bgzf.fa.gz

curl -o ncbiRefSeq.txt.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ncbiRefSeq.txt.gz
```

###### 5.3: Local OptiPrime

```
mkdir -p ~/P00_Final_Project_Data/tools

cd ~/P00_Final_Project_Data/tools

deactivate 2>/dev/null

uv venv --python 3.12 ~/P00_Final_Project_Data/tools/optiprime-env

source ~/P00_Final_Project_Data/tools/optiprime-env/bin/activate

cd ~/P00_Final_Project_Data/tools/optiprime-src

echo "scikit-learn>=1.3" > /tmp/overrides.txt

uv pip install --no-cache -r requirements.txt rs3 chex --override /tmp/overrides.txt

uv pip freeze > ~/P00_Final_Project_Data/tools/optiprime-requirements.txt

deactivate
```

## 6\. Configuration Parameters

See config.py to change any configurations. Some of note:
## <img src="tools/images_for_github/configtableimage.png" alt="config table" width="500">

## 7\. Tests

If changes are made to code, rerun tests in the following way:

```
source ~/venv/bin/activate && cd ~/BIOM5350-Final-Project

python3 -m pytest
```

See pytest documentation for optional flag

## 8\. Data Sources and External Tools

## <img src="tools/images_for_github/databasetableimage.png" alt="database table" width="500">

