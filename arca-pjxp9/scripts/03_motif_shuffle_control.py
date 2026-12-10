#!/usr/bin/env python3
"""Second control: scan the REAL plasmid with column-permuted versions of the ArcA matrix.

Why: shuffling the plasmid sequence (arca_scan.py) destroys real sequence structure, and an
AT-rich low-complexity motif can look 'enriched' on real DNA for that reason alone.
Permuting the motif's columns keeps the plasmid, the base preferences and the information
content, and only breaks the order that makes the motif ArcA-like.

Usage: python scripts/03_motif_shuffle_control.py data/MK673549.gb results/motifs/arca_strong.meme 1e-4 results/permctl_strong_1e-4.tsv 200
"""
import sys, random, tempfile, os
import numpy as np, pandas as pd
import importlib.util
spec = importlib.util.spec_from_file_location("scan", os.path.join(os.path.dirname(os.path.abspath(__file__)), "02_arca_scan.py"))
scan = importlib.util.module_from_spec(spec); spec.loader.exec_module(scan)

gb, motif, thr, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
n_perm = int(sys.argv[5]) if len(sys.argv) > 5 else 200
rng = random.Random(1)

rec, feats = scan.load_features(gb)
seq = str(rec.seq).upper()
lens, lab = scan.class_lengths(len(seq), feats)
classes = ["resistance", "transfer", "mobile", "metal", "other/backbone"]


def count(path):
    d = scan.run_fimo(path, seq, rec.id, thr)
    regs = [lab[int((s + e) // 2) - 1] for s, e in zip(d.start, d.stop)]
    return pd.Series(regs, dtype=object).value_counts().reindex(classes).fillna(0)


# read the matrix block of the motif file
lines = open(motif).read().splitlines()
i = next(k for k, l in enumerate(lines) if l.startswith("letter-probability matrix"))
head, rows = lines[:i + 1], [l for l in lines[i + 1:] if l.strip()]
obs = count(motif)
null = []
for _ in range(n_perm):
    perm = rows[:]; rng.shuffle(perm)
    with tempfile.NamedTemporaryFile("w", suffix=".meme", delete=False) as fh:
        fh.write("\n".join(head + perm) + "\n")
    null.append(count(fh.name)); os.unlink(fh.name)
null = pd.DataFrame(null)
res = pd.DataFrame({"region": classes, "length_kb": [round(lens.get(c, 0) / 1000, 1) for c in classes],
                    "hits": obs.values, "perm_mean": null.mean().round(2).values,
                    "perm_95pct": null.quantile(.95).values,
                    "empirical_p_enrichment": [round((1 + (null[c] >= obs[c]).sum()) / (1 + n_perm), 4) for c in classes]})
res.to_csv(out, sep="\t", index=False)
print(res.to_string(index=False))
