#!/usr/bin/env python3
"""ArcA motif scan of plasmid pJXP9 (MK673549) with FIMO.

Inputs : GenBank file of the plasmid, ArcA motif in MEME format (see build_arca_motif.py).
Steps  : 1) classify plasmid features into resistance / transfer (HGT) / backbone
         2) run FIMO (MEME Suite code, via pymemesuite) on the plasmid and on N shuffled controls
         3) assign each hit to a region class and nearest downstream gene
         4) compare hit density per region against the shuffled controls
Outputs: hits.tsv, region_summary.tsv, hit_map.png (all in --out)

Usage:
  python scripts/02_arca_scan.py --gb data/MK673549.gb --motif results/motifs/arca_strong.meme --thresh 1e-4 --n_shuffles 200 --out results/strong_1e-4
"""
import argparse, os, random, re, sys
import pandas as pd
from pymemesuite.common import MotifFile, Sequence
from pymemesuite.fimo import FIMO
from Bio import SeqIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# keyword rules (edit after looking at the real annotation)
#  Gene symbols are matched case-sensitively (a case-insensitive "tra" also matches
#  "transposase"/"transporter", which wrongly put IS elements and efflux pumps in "transfer").
TRANSFER = re.compile(r"\b(?:[Tt]ra|[Tt]rb|[Tt]rh|[Hh]td)[A-Z0-9]\b|conjugat|pilus|pilin|relaxase|type IV secret|coupling protein|oriT", re.I)
MOBILE = re.compile(r"mobile element|transposase|\bIS[A-Za-z]*\d|\bins[A-Z]\b|integrase|integron", re.I)
RESISTANCE = re.compile(r"\b(?:mcr|bla[A-Z]*|fos[A-Z]|flo[A-Z]|oqx[AB]|aa[cd][A-Z0-9()-]*|aph|sul\d|tet\(?[A-Z]|qnr|dfr[A-Z0-9]*|cat[AB]?|erm|mph|cmlA|int[Il]1|blmS)\b|"
                        r"antibiotic|efflux|aminoglycoside|chloramphenicol|florfenicol|fosfomycin|lactamase|"
                        r"dihydropteroate|phosphoethanolamine transferase|bleomycin|multidrug|resistance protein", re.I)
METAL = re.compile(r"tellur|\bter[A-Z]\b|arsen|\bars[A-Z]\b|copper|\bpco|\bsil[A-Z]\b|mercur|\bmer[A-Z]\b", re.I)
CLASS_ORDER = ["metal", "mobile", "resistance", "transfer"]  # low -> high priority when features overlap
UPSTREAM_WINDOW = 300  # bp upstream of a CDS start counted as its promoter region


def load_features(gb_path):
    rec = SeqIO.read(gb_path, "genbank")
    rows = []
    for f in rec.features:
        if f.type not in ("CDS", "oriT", "misc_feature", "mobile_element"):
            continue
        q = f.qualifiers
        text = " ".join(q.get("gene", []) + q.get("product", []) + q.get("note", []))
        label = (q.get("gene") or q.get("product") or q.get("locus_tag") or [f.type])[0]
        if f.type == "oriT" or TRANSFER.search(text):
            cls = "transfer"
        elif METAL.search(text):
            cls = "metal"
        elif RESISTANCE.search(text):
            cls = "resistance"
        elif MOBILE.search(text):
            cls = "mobile"
        else:
            cls = "other"
        rows.append(dict(type=f.type, label=label, start=int(f.location.start) + 1,
                         end=int(f.location.end), strand=f.location.strand or 1, cls=cls))
    return rec, pd.DataFrame(rows)


def region_of(pos, feats):
    """Class of the feature covering pos (transfer > resistance > other); backbone if none."""
    hit = feats[(feats.start <= pos) & (feats.end >= pos)]
    for c in reversed(CLASS_ORDER):
        if (hit.cls == c).any():
            return c
    return "other/backbone"


def downstream_gene(start, stop, feats):
    """Nearest CDS whose start is within UPSTREAM_WINDOW downstream of the hit (strand aware)."""
    best = None
    for _, g in feats[feats.type == "CDS"].iterrows():
        if g.strand == 1:
            d = g.start - stop
        else:
            d = start - g.end
        if 0 <= d <= UPSTREAM_WINDOW and (best is None or d < best[1]):
            best = (g.label, d)
    return best if best else ("", None)


def block_shuffle(seq, block=1000, rng=random):
    """Shuffle nucleotides inside each 1 kb block: keeps local GC content and coordinates."""
    out = []
    for i in range(0, len(seq), block):
        chunk = list(seq[i:i + block])
        rng.shuffle(chunk)
        out.append("".join(chunk))
    return "".join(out)


def run_fimo(motif_path, seq, name, thresh):
    """Scan one sequence (both strands) with FIMO. Returns one row per hit.
    start/stop are 1-based, start <= stop; strand tells which strand matched."""
    with MotifFile(motif_path) as mf:
        motif, bg = mf.read(), mf.background
    hits = FIMO(both_strands=True, threshold=thresh).score_motif(
        motif, [Sequence(seq, name=name.encode())], bg).matched_elements
    return pd.DataFrame([dict(start=min(h.start, h.stop), stop=max(h.start, h.stop), strand=h.strand,
                              score=h.score, pvalue=h.pvalue, qvalue=h.qvalue, matched=h.sequence)
                         for h in hits], columns=["start", "stop", "strand", "score", "pvalue", "qvalue", "matched"])


def write_fasta(path, name, seq):
    with open(path, "w") as fh:
        fh.write(f">{name}\n{seq}\n")


def class_lengths(L, feats):
    """bp of plasmid in each class (per-base, transfer > resistance > other)."""
    lab = ["other/backbone"] * L
    for c in CLASS_ORDER:
        for _, f in feats[feats.cls == c].iterrows():
            for p in range(f.start - 1, f.end):
                lab[p] = c
    return pd.Series(lab).value_counts().to_dict(), lab


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gb", required=True)
    ap.add_argument("--motif", required=True)
    ap.add_argument("--out", default="results")
    ap.add_argument("--thresh", type=float, default=1e-4, help="FIMO p-value threshold")
    ap.add_argument("--n_shuffles", type=int, default=100)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rng = random.Random(a.seed)

    rec, feats = load_features(a.gb)
    seq = str(rec.seq).upper()
    L = len(seq)
    lens, lab = class_lengths(L, feats)
    print(f"{rec.id}: {L} bp, {len(feats)} features; classes: {feats.cls.value_counts().to_dict()}")

    fa = os.path.join(a.out, "plasmid.fa")
    write_fasta(fa, rec.id, seq)
    obs = run_fimo(a.motif, seq, rec.id, a.thresh)
    obs["region"] = [lab[int((s + e) // 2) - 1] for s, e in zip(obs.start, obs.stop)]
    dg = [downstream_gene(int(s), int(e), feats) for s, e in zip(obs.start, obs.stop)]
    obs["downstream_gene"] = [g for g, _ in dg]
    obs["dist_to_gene_bp"] = [d for _, d in dg]
    obs.to_csv(os.path.join(a.out, "hits.tsv"), sep="\t", index=False)

    # shuffled controls (same coordinates, so hits can be binned into the same regions)
    null = []
    for i in range(a.n_shuffles):
        sh = block_shuffle(seq, rng=rng)
        d = run_fimo(a.motif, sh, f"shuf{i}", a.thresh)
        regs = [lab[int((s + e) // 2) - 1] for s, e in zip(d.start, d.stop)]
        null.append(pd.Series(regs).value_counts().to_dict())
    null = pd.DataFrame(null).fillna(0)

    rows = []
    for c in ["resistance", "transfer", "mobile", "metal", "other/backbone"]:
        n_obs = int((obs.region == c).sum())
        nl = null[c] if c in null else pd.Series([0] * a.n_shuffles)
        p = (1 + (nl >= n_obs).sum()) / (1 + len(nl))
        rows.append(dict(region=c, length_kb=round(lens.get(c, 0) / 1000, 1), hits=n_obs,
                         hits_per_kb=round(n_obs / max(lens.get(c, 1) / 1000, 1e-9), 3),
                         null_mean=round(nl.mean(), 2), null_95pct=nl.quantile(.95),
                         empirical_p_enrichment=round(p, 4)))
    summ = pd.DataFrame(rows)
    summ.to_csv(os.path.join(a.out, "region_summary.tsv"), sep="\t", index=False)
    print(summ.to_string(index=False))

    # map
    col = {"resistance": "tab:red", "transfer": "tab:blue", "mobile": "tab:orange",
           "metal": "tab:green", "other/backbone": "tab:gray"}
    fig, ax = plt.subplots(figsize=(11, 2.8))
    for _, f in feats[feats.cls != "other"].iterrows():
        ax.barh(0, f.end - f.start, left=f.start, height=.4, color=col[f.cls], alpha=.35)
    for _, h in obs.iterrows():
        ax.plot([h.start, h.start], [.3, .6], color=col[h.region], lw=1.2)
    ax.set_yticks([]); ax.set_xlim(0, L); ax.set_xlabel("position on plasmid (bp)")
    ax.set_title(f"ArcA motif hits on {rec.id} (red resistance, blue transfer, orange mobile, green metal)")
    fig.tight_layout(); fig.savefig(os.path.join(a.out, "hit_map.png"), dpi=200)


if __name__ == "__main__":
    sys.exit(main())
