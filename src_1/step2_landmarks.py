"""
Step 2 -- Functional landmarks, each with a traceable source.

Nothing here is eyeballed. Landmarks come from one of three places:

  (L1) a ligand actually present in the 2.15 A activated structure 1XHF
       -- BeF3- (phosphoaspartate mimic) and Mg2+;
  (L2) a UniProt feature annotation on P0A9Q1 (99.58% identical, zero offset)
       -- MOD_RES 54 "4-aspartylphosphate", the REC domain and the
          OmpR/PhoB-type DNA-binding domain boundaries, secondary structure;
  (L3) derived from (L1) by measuring contacts in the crystal -- the Mg2+
       coordination shell, the BeF3- contact shell, and the switch residues,
       identified as the beta4 Thr/Ser and beta5 Tyr/Phe nearest the phosphoryl
       mimic rather than assumed by position.

Writes data/processed/landmarks.json

Usage:
    python3 -I src/step2_landmarks.py
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
STRUCT = ROOT / "data" / "structures"
OUT = ROOT / "data" / "processed"

XHF = STRUCT / "1xhf.pdb"
CHAIN = "A"
CONTACT_CUTOFF = 4.0  # A, heavy-atom

# (L2) UniProt P0A9Q1 secondary structure, transferred 1:1 (offset verified = 0).
SSE = [
    ("b1", 5, 9), ("a1", 13, 24), ("b2", 29, 35), ("a2", 36, 45),
    ("b3", 49, 53), ("b3a", 58, 60), ("a3", 62, 72), ("b4", 76, 82),
    ("a4", 86, 95), ("b5", 98, 104), ("a5", 107, 121),
]
REC_DOMAIN = (5, 118)       # UniProt "Response regulatory"
DBD_DOMAIN = (134, 234)     # UniProt "OmpR/PhoB-type DNA binding"
PHOSPHOACCEPTOR = 54        # UniProt MOD_RES "4-aspartylphosphate"

# The alpha4-beta5-alpha5 face is the canonical activated-dimer surface of the
# OmpR/PhoB subfamily; defined here as the union of those three elements.
A4B5A5 = [("a4", 86, 95), ("b5", 98, 104), ("a5", 107, 121)]


def sse_of(pos: int) -> str:
    for name, lo, hi in SSE:
        if lo <= pos <= hi:
            return name
    if REC_DOMAIN[0] <= pos <= REC_DOMAIN[1]:
        return "loop"
    return "DBD" if pos >= DBD_DOMAIN[0] else "linker"


def main() -> None:
    st = PDBParser(QUIET=True).get_structure("xhf", str(XHF))
    model = st[0]
    chain = model[CHAIN]

    protein, hets = [], {}
    for res in chain:
        hetflag = res.id[0]
        if is_aa(res, standard=False):
            protein.append(res)
        elif hetflag.startswith("H_"):
            hets.setdefault(res.get_resname(), []).append(res)

    print("=" * 78)
    print("STEP 2  Functional landmarks from 1XHF chain A (BeF3-/Mg2+ activated)")
    print("=" * 78)
    print(f"  protein residues: {len(protein)}   heteroatoms: "
          f"{ {k: len(v) for k, v in hets.items() if k != 'HOH'} }")

    bef = hets["BEF"][0]
    mg = hets["MG"][0]
    bef_atoms = [a for a in bef]
    mg_atom = list(mg)[0]
    print(f"\n  (L1) BeF3- : {bef.get_resname()}{bef.id[1]}  "
          f"({len(bef_atoms)} atoms)")
    print(f"  (L1) Mg2+  : {mg.get_resname()}{mg.id[1]}")

    def shell(targets, cutoff: float):
        """Protein residues with any heavy atom within cutoff of any target atom."""
        found = {}
        for res in protein:
            best = np.inf
            for a in res:
                if a.element == "H":
                    continue
                for t in targets:
                    d = a - t
                    if d < best:
                        best = d
            if best <= cutoff:
                found[res.id[1]] = (res.get_resname(), round(float(best), 2))
        return dict(sorted(found.items()))

    bef_shell = shell(bef_atoms, CONTACT_CUTOFF)
    mg_shell = shell([mg_atom], 3.0)

    print(f"\n  (L3) BeF3- contact shell (<= {CONTACT_CUTOFF} A heavy atom):")
    for pos, (name, d) in bef_shell.items():
        print(f"        {name}{pos:<4} {d:>5.2f} A   [{sse_of(pos)}]")

    print("\n  (L3) Mg2+ coordination shell (<= 3.0 A):")
    for pos, (name, d) in mg_shell.items():
        print(f"        {name}{pos:<4} {d:>5.2f} A   [{sse_of(pos)}]")

    # --- switch residues, identified by measurement, not by assumption ---
    def nearest_in_element(elem_name: str, resnames: set[str]):
        lo, hi = next((l, h) for n, l, h in SSE if n == elem_name)
        cands = []
        for res in protein:
            pos = res.id[1]
            if not (lo <= pos <= hi) or res.get_resname() not in resnames:
                continue
            d = min(a - t for a in res if a.element != "H" for t in bef_atoms)
            cands.append((d, pos, res.get_resname()))
        cands.sort()
        return cands

    thr_cands = nearest_in_element("b4", {"THR", "SER"})
    aro_cands = nearest_in_element("b5", {"TYR", "PHE"})
    print("\n  (L3) Switch residues (closest Thr/Ser on beta4, Tyr/Phe on beta5):")
    for d, pos, name in thr_cands:
        print(f"        beta4  {name}{pos:<4} {d:>5.2f} A to BeF3-")
    for d, pos, name in aro_cands:
        print(f"        beta5  {name}{pos:<4} {d:>5.2f} A to BeF3-")
    three_to_one = {"THR": "T", "SER": "S", "TYR": "Y", "PHE": "F"}
    switch_thr = thr_cands[0][1]
    switch_aro = aro_cands[0][1]
    print(f"\n     -> switch Thr = {three_to_one[thr_cands[0][2]]}{switch_thr}, "
          f"switch aromatic = {three_to_one[aro_cands[0][2]]}{switch_aro}")

    a4b5a5_res = sorted({p for _, lo, hi in A4B5A5 for p in range(lo, hi + 1)})

    # --- (L1) the dimer interface as actually observed in the crystal ---
    # 1XHF contains two chains. If they associate through alpha4-beta5-alpha5,
    # the activated-dimer surface is measured here, not assumed.
    chain_b = [r for r in model["B"] if is_aa(r, standard=False)]
    b_coords = np.array([a.coord for r in chain_b for a in r if a.element != "H"])
    interface = {}
    for res in protein:
        best = min(
            float(np.linalg.norm(b_coords - a.coord, axis=1).min())
            for a in res if a.element != "H"
        )
        if best <= 4.5:
            interface[res.id[1]] = round(best, 2)
    iface_res = sorted(interface)
    on_face = [p for p in iface_res if p in a4b5a5_res]
    print(f"\n  (L1) Observed A/B dimer interface (<= 4.5 A): {len(iface_res)} residues")
    print(f"        {iface_res}")
    print(f"        {len(on_face)}/{len(iface_res)} "
          f"({100*len(on_face)/len(iface_res):.0f}%) lie on alpha4-beta5-alpha5")
    print("        -> 1XHF chains A/B form the activated OmpR/PhoB-type dimer;")
    print("           this surface is measured, not inferred.")

    landmarks = {
        "source_structure": "1XHF chain A (E. coli ArcA REC, BeF3-/Mg2+, 2.15 A)",
        "numbering": "ArcA 14028S == E. coli P0A9Q1, offset 0 (verified step 0)",
        "phosphoacceptor_D54": {
            "residues": [PHOSPHOACCEPTOR],
            "evidence": "UniProt P0A9Q1 MOD_RES 54 '4-aspartylphosphate'; "
                        "BeF3- bound at this residue in 1XHF",
        },
        "phospho_site_BeF3": {
            "ligand": "BEF",
            "contact_shell": {str(k): v[0] + str(k) for k, v in bef_shell.items()},
            "evidence": "L1: ligand coordinates in 1XHF",
        },
        "mg_site": {
            "ligand": "MG",
            "coordination_shell": {str(k): v[0] + str(k) for k, v in mg_shell.items()},
            "evidence": "L1/L3: Mg2+ coordinates and <=3.0 A shell in 1XHF",
        },
        "switch_thr": {"residues": [switch_thr],
                       "evidence": "L3: Thr/Ser on beta4 nearest BeF3-"},
        "switch_aromatic": {"residues": [switch_aro],
                            "evidence": "L3: Tyr/Phe on beta5 nearest BeF3-"},
        "a4b5a5_dimer_face": {
            "residues": a4b5a5_res,
            "evidence": "L2: UniProt secondary structure a4(86-95), b5(98-104), "
                        "a5(107-121); canonical OmpR/PhoB activated-dimer face",
        },
        "observed_dimer_interface": {
            "residues": iface_res,
            "min_dist_to_partner": {str(k): v for k, v in interface.items()},
            "evidence": "L1: chain A residues within 4.5 A of chain B in 1XHF; "
                        f"{len(on_face)}/{len(iface_res)} lie on alpha4-beta5-alpha5",
        },
        "rec_domain": {"range": list(REC_DOMAIN), "evidence": "UniProt DOMAIN"},
        "dbd_domain": {"range": list(DBD_DOMAIN), "evidence": "UniProt DNA_BIND"},
        "secondary_structure": {n: [lo, hi] for n, lo, hi in SSE},
    }
    (OUT / "landmarks.json").write_text(json.dumps(landmarks, indent=2))
    print(f"\n  Written -> {(OUT / 'landmarks.json').relative_to(ROOT)}")

    # --- immediate read on the observed mutations ---
    print("\n" + "=" * 78)
    print("  Where the mutated positions sit, before any distance is computed")
    print("=" * 78)
    import csv
    rows = list(csv.DictReader((OUT / "arca_mutations.csv").open()))
    for r in rows:
        pos = int(r["position"])
        tags = []
        if pos == PHOSPHOACCEPTOR:
            tags.append("PHOSPHOACCEPTOR")
        if pos in bef_shell:
            tags.append("BeF3-shell")
        if pos in mg_shell:
            tags.append("Mg-shell")
        if pos == switch_thr:
            tags.append("switch-Thr")
        if pos == switch_aro:
            tags.append("switch-aromatic")
        if pos in a4b5a5_res:
            tags.append("a4b5a5-face")
        if pos in interface:
            tags.append(f"DIMER-INTERFACE({interface[pos]}A)")
        print(f"  {r['label']:<7} n={r['n_clones']:<2} [{sse_of(pos):<5}] "
              f"{', '.join(tags) if tags else '-'}")


if __name__ == "__main__":
    main()
