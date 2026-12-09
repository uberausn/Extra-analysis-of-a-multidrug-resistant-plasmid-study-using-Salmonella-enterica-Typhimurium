"""
Step 3 -- Map every mutated position and measure it.

Measurement policy (set by the Step 1 result, not by convenience):

  * REC-domain positions are measured on 1XHF chain A -- experimental, 2.15 A,
    activated, with BeF3- and Mg2+ in place, and with chain B present so the
    activated-dimer interface is real rather than modelled.
  * DBD-domain positions are measured on the AlphaFold model, which is the only
    source of DBD coordinates for ArcA.
  * NO distance is ever computed across the two domains. Step 1 measured a mean
    inter-domain PAE of ~25 A: the relative orientation of REC and DBD is simply
    not determined, so any cross-domain number would be fiction.

  * All distances are MINIMUM HEAVY-ATOM distances, not Ca-Ca. A side chain that
    contacts a landmark can easily sit 8 A away by Ca.
  * RSA uses Shrake-Rupley SASA normalised by the Tien et al. (2013) theoretical
    maximum ASA. REC positions are reported both as isolated monomer and within
    the dimer, so dRSA exposes which positions are buried BY dimerisation.

DBD DNA-contacting residues have no ArcA-specific experimental source, so they
are transferred from the PhoB effector domain / pho box DNA complex (1GXP) by
pairwise alignment of the two DNA-binding domains. That transfer is approximate
and is labelled as such in the output.

Usage:
    python3 -I src/step3_map_measure.py
"""
from __future__ import annotations

import csv
import json
import warnings
from pathlib import Path

import numpy as np
from Bio import Align
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ShrakeRupley

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
STRUCT = ROOT / "data" / "structures"
PROC = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
TABLES.mkdir(parents=True, exist_ok=True)

# Tien et al. (2013) PLoS ONE 8:e80635 -- theoretical maximum ASA (A^2)
MAX_ASA = {
    "A": 129, "R": 274, "N": 195, "D": 193, "C": 167, "E": 223, "Q": 225,
    "G": 104, "H": 224, "I": 197, "L": 201, "K": 236, "M": 224, "F": 240,
    "P": 159, "S": 155, "T": 172, "W": 285, "Y": 263, "V": 174,
}
THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E",
    "GLN": "Q", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "MSE": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T",
    "TRP": "W", "TYR": "Y", "VAL": "V",
}

parser = PDBParser(QUIET=True)
sr = ShrakeRupley()


def heavy(res):
    return [a for a in res if a.element not in ("H", "D")]


def min_dist(res_a, atoms_b) -> float:
    if not atoms_b:
        return float("nan")
    coords = np.array([a.coord for a in atoms_b])
    return float(min(np.linalg.norm(coords - a.coord, axis=1).min()
                     for a in heavy(res_a)))


def sidechain_atoms(res):
    sc = [a for a in heavy(res) if a.get_id() not in ("N", "CA", "C", "O")]
    return sc if sc else heavy(res)  # glycine: fall back to backbone


def rsa_map(chain_residues, structure_for_sasa, level="R") -> dict[int, float]:
    sr.compute(structure_for_sasa, level=level)
    out = {}
    for res in chain_residues:
        aa = THREE_TO_ONE.get(res.get_resname())
        if aa is None:
            continue
        out[res.id[1]] = 100.0 * res.sasa / MAX_ASA[aa]
    return out


def phob_dna_contacts() -> tuple[dict[int, int], list[int]]:
    """Return (phob_pos -> arca_pos map, ArcA positions equivalent to PhoB DNA contacts)."""
    st = parser.get_structure("gxp", str(STRUCT / "1gxp.pdb"))[0]
    prot = [r for r in st["A"] if is_aa(r, standard=False)]
    dna_atoms = [a for ch in ("C", "D") for r in st[ch] for a in r
                 if a.element not in ("H", "D")]
    contacts = {r.id[1]: round(min_dist(r, dna_atoms), 2)
                for r in prot if min_dist(r, dna_atoms) <= 4.5}

    phob_seq = "".join(THREE_TO_ONE.get(r.get_resname(), "X") for r in prot)
    phob_nums = [r.id[1] for r in prot]
    arca = (PROC / "arcA_14028_reference.txt").read_text().strip()
    arca_dbd = arca[130:]  # 131..238

    aligner = Align.PairwiseAligner(scoring="blastp", mode="global")
    aligner.open_gap_score, aligner.extend_gap_score = -11, -1
    aln = aligner.align(arca_dbd, phob_seq)[0]

    mapping: dict[int, int] = {}
    ai, pi = 0, 0
    for a_char, p_char in zip(aln[0], aln[1]):
        if a_char != "-" and p_char != "-":
            mapping[phob_nums[pi]] = 131 + ai
        if a_char != "-":
            ai += 1
        if p_char != "-":
            pi += 1

    ident = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != "-")
    pct = 100 * ident / max(1, sum(1 for x, y in zip(aln[0], aln[1])
                                   if x != "-" and y != "-"))
    print(f"  ArcA DBD vs PhoB DBD (1GXP): {pct:.1f}% identity over aligned columns")
    arca_contacts = sorted({mapping[p] for p in contacts if p in mapping})
    print(f"  PhoB residues contacting DNA (<=4.5 A): {sorted(contacts)}")
    print(f"  -> transferred onto ArcA numbering          : {arca_contacts}")
    return mapping, arca_contacts


def main() -> None:
    muts = list(csv.DictReader((PROC / "arca_mutations.csv").open()))
    landmarks = json.loads((PROC / "landmarks.json").read_text())
    sse = landmarks["secondary_structure"]

    print("=" * 78)
    print("STEP 3.1  DBD DNA-contact landmarks transferred from PhoB (1GXP)")
    print("=" * 78)
    _, dna_contact_positions = phob_dna_contacts()

    # ---------- REC: experimental activated dimer 1XHF ----------
    xhf_struct = parser.get_structure("xhf", str(STRUCT / "1xhf.pdb"))
    xhf = xhf_struct[0]
    rec_A = [r for r in xhf["A"] if is_aa(r, standard=False)]
    by_pos = {r.id[1]: r for r in rec_A}

    bef = next(r for r in xhf["A"] if r.get_resname() == "BEF")
    mg = next(r for r in xhf["A"] if r.get_resname() == "MG")
    bef_atoms, mg_atoms = list(bef), list(mg)
    d54_sc = sidechain_atoms(by_pos[54])
    t81_sc = sidechain_atoms(by_pos[81])
    y100_sc = sidechain_atoms(by_pos[100])
    chainB_atoms = [a for r in xhf["B"] if is_aa(r, standard=False)
                    for a in heavy(r)]

    # RSA in the dimer, then for the isolated monomer
    rsa_dimer = rsa_map(rec_A, xhf, level="R")
    mono_struct = parser.get_structure("mono", str(STRUCT / "1xhf.pdb"))[0]
    for ch in [c.id for c in mono_struct if c.id != "A"]:
        mono_struct.detach_child(ch)
    mono_res = [r for r in mono_struct["A"] if is_aa(r, standard=False)]
    rsa_mono = rsa_map(mono_res, mono_struct, level="R")

    # ---------- DBD: AlphaFold ----------
    af_struct = parser.get_structure("af", str(STRUCT / "AF-A0A0F6BBE4-F1.pdb"))[0]
    af_all = [r for r in af_struct["A"] if is_aa(r, standard=False)]
    af_by_pos = {r.id[1]: r for r in af_all}
    # isolate the DBD so RSA is not contaminated by an undetermined domain packing
    dbd_struct = parser.get_structure("dbd", str(STRUCT / "AF-A0A0F6BBE4-F1.pdb"))[0]
    for r in [r for r in dbd_struct["A"] if r.id[1] < 131]:
        dbd_struct["A"].detach_child(r.id)
    dbd_res = [r for r in dbd_struct["A"] if is_aa(r, standard=False)]
    rsa_dbd = rsa_map(dbd_res, dbd_struct, level="R")
    dna_atoms_arca = [a for p in dna_contact_positions if p in af_by_pos
                      for a in heavy(af_by_pos[p])]

    def sse_of(pos: int) -> str:
        for name, (lo, hi) in sse.items():
            if lo <= pos <= hi:
                return name
        return "loop" if pos <= 121 else ("linker" if pos < 134 else "DBD")

    rows = []
    for m in muts:
        pos = int(m["position"])
        rec = pos <= 122
        row = dict(
            label=m["label"], position=pos, wt_aa=m["wt_aa"], mut_aa=m["mut_aa"],
            n_clones=int(m["n_clones"]), domain=m["domain"],
            is_nonsense=m["is_nonsense"] == "True",
            treatment=m["treatment"], ss_element=sse_of(pos),
            source="1XHF_A (X-ray 2.15A, activated dimer)" if rec
                   else "AlphaFold AF-A0A0F6BBE4-F1",
        )
        if rec:
            r = by_pos[pos]
            row.update(
                dist_to_D54_sidechain=round(min_dist(r, d54_sc), 2),
                dist_to_BeF3=round(min_dist(r, bef_atoms), 2),
                dist_to_Mg=round(min_dist(r, mg_atoms), 2),
                dist_to_switch_T81=round(min_dist(r, t81_sc), 2),
                dist_to_switch_Y100=round(min_dist(r, y100_sc), 2),
                dist_to_dimer_partner=round(min_dist(r, chainB_atoms), 2),
                rsa_monomer=round(rsa_mono.get(pos, float("nan")), 1),
                rsa_dimer=round(rsa_dimer.get(pos, float("nan")), 1),
                dist_to_DNA_contacts="",
                rsa_dbd="",
            )
            row["d_rsa_on_dimerisation"] = round(
                row["rsa_monomer"] - row["rsa_dimer"], 1)
        else:
            r = af_by_pos[pos]
            for k in ("dist_to_D54_sidechain", "dist_to_BeF3", "dist_to_Mg",
                      "dist_to_switch_T81", "dist_to_switch_Y100",
                      "dist_to_dimer_partner", "rsa_monomer", "rsa_dimer",
                      "d_rsa_on_dimerisation"):
                row[k] = ""
            row["dist_to_DNA_contacts"] = round(min_dist(r, dna_atoms_arca), 2)
            row["rsa_dbd"] = round(rsa_dbd.get(pos, float("nan")), 1)
        rows.append(row)

    fields = ["label", "position", "wt_aa", "mut_aa", "n_clones", "domain",
              "ss_element", "is_nonsense", "dist_to_D54_sidechain", "dist_to_BeF3",
              "dist_to_Mg", "dist_to_switch_T81", "dist_to_switch_Y100",
              "dist_to_dimer_partner", "rsa_monomer", "rsa_dimer",
              "d_rsa_on_dimerisation", "dist_to_DNA_contacts", "rsa_dbd",
              "treatment", "source"]
    out = TABLES / "mutation_structural_measurements.csv"
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print("\n" + "=" * 78)
    print("STEP 3.2  REC-domain measurements (1XHF chain A, activated dimer)")
    print("=" * 78)
    print(f"  {'mut':<7}{'n':>2}  {'SS':<5}{'D54':>6}{'BeF3':>6}{'Mg':>6}"
          f"{'T81':>6}{'Y100':>6}{'dimer':>7}{'RSAm':>6}{'dRSA':>6}")
    for r in rows:
        if r["domain"] != "REC":
            continue
        print(f"  {r['label']:<7}{r['n_clones']:>2}  {r['ss_element']:<5}"
              f"{r['dist_to_D54_sidechain']:>6.1f}{r['dist_to_BeF3']:>6.1f}"
              f"{r['dist_to_Mg']:>6.1f}{r['dist_to_switch_T81']:>6.1f}"
              f"{r['dist_to_switch_Y100']:>6.1f}{r['dist_to_dimer_partner']:>7.1f}"
              f"{r['rsa_monomer']:>6.1f}{r['d_rsa_on_dimerisation']:>6.1f}")

    print("\n" + "=" * 78)
    print("STEP 3.3  DBD-domain measurements (AlphaFold; DNA contacts via PhoB)")
    print("=" * 78)
    print(f"  {'mut':<7}{'n':>2}  {'dist_to_DNA_contacts':>22}{'RSA':>7}")
    for r in rows:
        if r["domain"] != "DBD":
            continue
        print(f"  {r['label']:<7}{r['n_clones']:>2}  "
              f"{r['dist_to_DNA_contacts']:>22.1f}{r['rsa_dbd']:>7.1f}")

    print(f"\n  Written -> {out.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
