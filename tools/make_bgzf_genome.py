"""
tools/make_bgzf_genome.py

Streams a FASTA (stdin) into an uppercase BGZF-compressed FASTA that pyfaidx
can read with random access. The uncompressed genome is never written to disk.

Usage (from the repo root):
  gunzip -c ~/P00_Final_Project_Data/genome/hg38.fa.gz | \
    python3 tools/make_bgzf_genome.py ~/P00_Final_Project_Data/genome/hg38_bgzf.fa.gz
Fresh account (no local copy):
  curl -s https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz | gunzip -c | \
    python3 tools/make_bgzf_genome.py ~/P00_Final_Project_Data/genome/hg38_bgzf.fa.gz
"""

import sys

from Bio import bgzf


def main(out_path):
    with bgzf.BgzfWriter(out_path, "wb") as out:
        for line in sys.stdin:
            out.write(line if line.startswith(">") else line.upper())


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: ... | python3 tools/make_bgzf_genome.py OUTPUT.fa.gz")
    main(sys.argv[1])