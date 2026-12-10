"""Step 04 - Host (chromosomal) mutated genes from Data S8/S9 and ArcA-regulon enrichment.

Run from the repo root:
    python scripts/04_supplement_host_mutations.py
Inputs : data/msystems.01197-24-s0002.xlsx (sheets 'supplement data8', 'supplement data9')
         data/ArcA.csv (RegulonDB ArcA binding sites)
Outputs: results/supplement_data8.csv, results/supplement_data9.csv, results/regulon_enrichment.txt
(Originally run inline; consolidated here.)
Test: one-sided hypergeometric, asking whether mutated genes are over-represented in the
ArcA regulon. N_GENOME = 4500 is an ASSUMED Salmonella gene count (approximation).
"""
import os
import pandas as pd
from scipy.stats import hypergeom

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
XL = os.path.join(ROOT, "data", "msystems.01197-24-s0002.xlsx")
CSV = os.path.join(ROOT, "data", "ArcA.csv")
OUT = os.path.join(ROOT, "results"); os.makedirs(OUT, exist_ok=True)
N_GENOME = 4500

def parse(sheet, out):
    """Sheet layout: row 1 = group names, row 3+ = gene, per-group mutation counts."""
    raw = pd.read_excel(XL, sheet, header=None)
    groups = list(raw.iloc[1, 1:].dropna())
    df = raw.iloc[3:, :1 + len(groups)].copy()
    df.columns = ["gene"] + groups
    df = df.dropna(subset=["gene"])
    df[groups] = df[groups].apply(pd.to_numeric, errors="coerce").fillna(0)
    df["total"] = df[groups].sum(axis=1)
    df["n_groups"] = (df[groups] > 0).sum(axis=1)
    df = df[df.total > 0]
    df.to_csv(os.path.join(OUT, out), index=False)
    return df

# ArcA regulon gene names from the RegulonDB table (regulated genes + promoter names minus trailing 'p')
r = pd.read_csv(CSV)
regulon = set()
for s in r["regulatedGenes_name"].dropna():
    regulon.update(g.strip() for g in str(s).split(";") if g.strip())
for p in r["regulatedEntity_name"].dropna():
    p = str(p)
    if p.endswith("p"):
        regulon.add(p[:-1])

lines = [f"ArcA regulon genes: {len(regulon)} (assumed genome size N={N_GENOME})"]
for sheet, out in [("supplement data8", "supplement_data8.csv"), ("supplement data9", "supplement_data9.csv")]:
    df = parse(sheet, out)
    mut = set(df.gene)
    k = len(mut & regulon); n = len(mut)
    exp = n * len(regulon) / N_GENOME
    p = hypergeom.sf(k - 1, N_GENOME, len(regulon), n)
    lines.append(f"{sheet}: {k}/{n} mutated genes in regulon (expected ~{exp:.1f}), hypergeometric p={p:.3f}")
    lines.append("  top genes: " + ", ".join(f"{g}({int(t)})" for g, t in df.nlargest(8, "total")[["gene", "total"]].values))
open(os.path.join(OUT, "regulon_enrichment.txt"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
