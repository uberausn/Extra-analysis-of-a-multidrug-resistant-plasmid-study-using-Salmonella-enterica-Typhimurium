"""
Step 0 -- Ground truth.

1. Load ArcA from S. Typhimurium ATCC 14028S (ACY91847.1, chromosome CP001363 --
   the reference the paper mapped reads against) and E. coli K-12 (UniProt P0A9Q1).
2. Pairwise-align them; confirm the numbering offset is zero before transferring any
   E. coli functional annotation onto Salmonella numbering.
3. Parse Table S4 (the supplementary mutation table) from the paper's .docx.
4. Validate every reported wild-type residue against the 14028S reference.
5. Emit a clean CSV: position, wt_aa, mut_aa, n_clones, treatment, domain.

Usage:
    python3 -I src/step0_mutation_table.py
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import docx
from Bio import Align

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)

SUPP_DOCX = RAW / "msystems.01197-24-s0001.docx"
TABLE_S4_INDEX = 3  # 4th table in the supplement = Table S4

# Domain boundaries for the OmpR/PhoB-family response regulator ArcA.
# REC (receiver) domain ~1-119; linker ~120-130; wHTH DNA-binding domain ~131-238.
# Confirmed downstream against Pfam PF00072 (Response_reg) / PF00486 (Trans_reg_C) hits.
REC_END = 119
DBD_START = 131


def read_fasta(path: Path) -> tuple[str, str]:
    header, seq = None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            header = line[1:]
        elif line.strip():
            seq.append(line.strip())
    return header, "".join(seq)


def assign_domain(pos: int) -> str:
    if pos <= REC_END:
        return "REC"
    if pos >= DBD_START:
        return "DBD"
    return "linker"


def parse_table_s4(path: Path) -> list[dict]:
    """Table S4: 'Mutation site' | 'Number' | 'Drug treatment'."""
    doc = docx.Document(str(path))
    table = doc.tables[TABLE_S4_INDEX]
    rows = [[c.text.strip() for c in r.cells] for r in table.rows]
    header = [h.lower() for h in rows[0]]
    assert "mutation site" in header[0], f"unexpected Table S4 header: {rows[0]}"

    records = []
    # e.g. "A66V" or "Q72*" (nonsense)
    pat = re.compile(r"^([A-Z])(\d+)([A-Z*])$")
    for site, number, treatment in rows[1:]:
        m = pat.match(site)
        if not m:
            raise ValueError(f"unparsable mutation label: {site!r}")
        wt, pos, mut = m.group(1), int(m.group(2)), m.group(3)
        records.append(
            {
                "label": site,
                "position": pos,
                "wt_aa": wt,
                "mut_aa": mut,
                "n_clones": int(number),
                "treatment": treatment,
                "is_nonsense": mut == "*",
                "domain": assign_domain(pos),
            }
        )
    return records


def main() -> None:
    hdr_stm, stm = read_fasta(RAW / "arcA_14028.fasta")
    hdr_eco, eco = read_fasta(RAW / "arcA_ecoli_P0A9Q1.fasta")

    print("=" * 78)
    print("STEP 0.1-0.3  Reference sequences and numbering check")
    print("=" * 78)
    print(f"  S. Typhimurium ATCC 14028S : {hdr_stm[:60]}  ({len(stm)} aa)")
    print(f"  E. coli K-12 ArcA          : P0A9Q1  ({len(eco)} aa)")

    aligner = Align.PairwiseAligner(scoring="blastp", mode="global")
    aln = aligner.align(stm, eco)[0]
    a_stm, a_eco = aln[0], aln[1]
    ident = sum(1 for x, y in zip(a_stm, a_eco) if x == y and x != "-")
    gaps = a_stm.count("-") + a_eco.count("-")
    pct = 100 * ident / len(a_stm)

    print(f"\n  Global alignment length : {len(a_stm)}")
    print(f"  Identities              : {ident}/{len(a_stm)}  ({pct:.2f}%)")
    print(f"  Gaps (indels)           : {gaps}")
    diffs = [(i + 1, x, y) for i, (x, y) in enumerate(zip(stm, eco)) if x != y]
    print(f"  Mismatches              : {diffs}")
    offset_ok = gaps == 0 and len(stm) == len(eco)
    print(f"\n  >> NUMBERING OFFSET = 0 : {offset_ok}")
    if offset_ok:
        print("     Ungapped, equal length -> E. coli residue numbering transfers")
        print("     1:1 onto Salmonella. D54, switch residues etc. keep their numbers.")
    else:
        raise SystemExit("!! Indel present -- numbering must be remapped before use.")

    print("\n" + "=" * 78)
    print("STEP 0.4  Table S4 -> validated mutation table")
    print("=" * 78)
    records = parse_table_s4(SUPP_DOCX)

    bad = []
    for r in records:
        ref_aa = stm[r["position"] - 1]
        r["ref_aa_14028"] = ref_aa
        r["wt_matches_ref"] = ref_aa == r["wt_aa"]
        if not r["wt_matches_ref"]:
            bad.append(r)

    print(f"  Substitutions listed : {len(records)}")
    print(f"  Total clones         : {sum(r['n_clones'] for r in records)}")
    print(f"  WT-residue mismatches: {len(bad)}")
    if bad:
        for r in bad:
            print(f"     !! {r['label']}: table says WT={r['wt_aa']}, "
                  f"reference has {r['ref_aa_14028']}")
    else:
        print("  >> ALL wild-type residues match ACY91847.1 / CP001363. "
              "No quarantine needed.")

    by_domain: dict[str, int] = {}
    for r in records:
        by_domain[r["domain"]] = by_domain.get(r["domain"], 0) + r["n_clones"]
    print(f"\n  Clones by domain     : {by_domain}")
    print("  Paper states         : {'REC': 31, 'DBD': 5}")

    nonsense = [r for r in records if r["is_nonsense"]]
    print(f"\n  Nonsense (truncating) mutations: "
          f"{[r['label'] for r in nonsense]}  "
          f"-> {sum(r['n_clones'] for r in nonsense)} clone(s)")

    out_csv = OUT / "arca_mutations.csv"
    fields = ["label", "position", "wt_aa", "mut_aa", "n_clones", "treatment",
              "domain", "is_nonsense", "ref_aa_14028", "wt_matches_ref"]
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(records)
    print(f"\n  Written -> {out_csv.relative_to(ROOT)}")

    (OUT / "arcA_14028_reference.txt").write_text(stm + "\n")
    print(f"  Written -> {(OUT / 'arcA_14028_reference.txt').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
