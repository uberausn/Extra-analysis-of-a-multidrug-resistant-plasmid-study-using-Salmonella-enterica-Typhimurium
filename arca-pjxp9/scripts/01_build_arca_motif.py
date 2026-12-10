#!/usr/bin/env python3
"""Build ArcA position weight matrices (MEME format) from the RegulonDB binding-site table.

Input : ArcA.csv downloaded from RegulonDB (column regulatoryBindingSite_sequence;
        the binding site itself is the UPPERCASE part, flanks are lowercase).
Steps : 1) keep 15-bp sites (the dominant length), 2) remove duplicates by genomic
           coordinates (the same site is listed once per regulated promoter),
        3) orient all sites consistently (the table mixes forward/reverse sites)
           by iterating: build matrix -> flip each site to its best-scoring strand,
        4) write MEME-format motifs with the plasmid's base composition as background.
Usage : python scripts/01_build_arca_motif.py data/ArcA.csv data/MK673549.fasta results/motifs
Outputs: arca_strong.meme (confidence S/C), arca_all.meme (all levels), sites_oriented.tsv
"""
import os, re, sys
import numpy as np, pandas as pd
from Bio import SeqIO

CSV, FASTA, OUT = sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "."
os.makedirs(OUT, exist_ok=True)
B = "ACGT"
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]

# background = base composition of the plasmid that will be scanned
seq = str(next(SeqIO.parse(FASTA, "fasta")).seq).upper()
bg = np.array([seq.count(b) for b in B], float); bg /= bg.sum()

df = pd.read_csv(CSV).dropna(subset=["regulatoryBindingSite_sequence"]).copy()
df["site"] = df.regulatoryBindingSite_sequence.apply(lambda s: "".join(re.findall(r"[ACGT]+", s)))
df = df[df.site.str.len() == 15]
df["coord"] = df.regulatoryBindingSite_leftPos.astype(int).astype(str) + "-" + df.regulatoryBindingSite_RightPos.astype(int).astype(str)
# same coordinates = same genomic site; keep the strongest confidence level
rank = {"C": 0, "S": 1, "W": 2}
df["r"] = df.confidenceLevel.map(rank)
df = df.sort_values("r").drop_duplicates("coord")
print(f"unique 15-bp sites: {len(df)}  confidence: {df.confidenceLevel.value_counts().to_dict()}")


def pwm(sites, pc=0.5):
    m = np.array([[s[i] == b for b in B] for s in sites for i in range(15)], float).reshape(len(sites), 15, 4).sum(0)
    return (m + pc * bg) / (len(sites) + pc)


def orient(sites, iters=20):
    cur = list(sites)
    for _ in range(iters):
        p = pwm(cur); lp = np.log2(p / bg)
        score = lambda s: sum(lp[i, B.index(c)] for i, c in enumerate(s))
        new = [s if score(s) >= score(rc(s)) else rc(s) for s in cur]
        if new == cur:
            break
        cur = new
    return cur


def write_meme(path, name, sites):
    p = pwm(sites)
    with open(path, "w") as fh:
        fh.write("MEME version 4\n\nALPHABET= ACGT\n\nstrands: + -\n\nBackground letter frequencies\n")
        fh.write(" ".join(f"{b} {f:.4f}" for b, f in zip(B, bg)) + "\n\n")
        fh.write(f"MOTIF {name}\n\nletter-probability matrix: alength= 4 w= 15 nsites= {len(sites)} E= 0\n")
        for row in p:
            fh.write(" ".join(f"{x:.6f}" for x in row) + "\n")
    return p


def consensus(p):
    return "".join(B[i] if p[k, i] >= .5 else ("[" + B[i] + "]" if p[k, i] >= .35 else "n") for k, i in enumerate(p.argmax(1)))


rows = []
for tag, sub in [("strong", df[df.confidenceLevel.isin(["S", "C"])]), ("all", df)]:
    sites = orient(sub.site.tolist())
    p = write_meme(f"{OUT}/arca_{tag}.meme", f"ArcA_RegulonDB_{tag}", sites)
    print(f"{tag}: {len(sites)} sites, consensus {consensus(p)}")
    pd.DataFrame({"site": sites}).assign(set=tag).to_csv(f"{OUT}/sites_oriented_{tag}.tsv", sep="\t", index=False)
print("background ACGT:", np.round(bg, 3))
