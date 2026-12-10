"""Step 00 - Convert the pJXP9 GenBank record (MK673549) to FASTA.

Run from the repo root:
    python scripts/00_gb_to_fasta.py data/MK673549.gb data/MK673549.fasta
(Originally run inline; consolidated here so the whole pipeline is reproducible.)
"""
import sys
from Bio import SeqIO

gb, fa = sys.argv[1], sys.argv[2]
rec = SeqIO.read(gb, "genbank")
SeqIO.write(rec, fa, "fasta")
print(f"{rec.id}: {len(rec.seq):,} bp written to {fa}")
