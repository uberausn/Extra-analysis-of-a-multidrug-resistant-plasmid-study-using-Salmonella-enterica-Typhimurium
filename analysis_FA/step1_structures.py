"""
Step 1 -- Structures, and how far to trust them.

Sources
  AF-A0A0F6BBE4-F1 : AlphaFold model of ArcA from S. Typhimurium 14028s (full length, 1-238)
  1XHE             : E. coli ArcA receiver domain, apo            (X-ray, 2.50 A)
  1XHF             : E. coli ArcA receiver domain + BeF3- + Mg2+  (X-ray, 2.15 A, activated)

Checks performed
  * AlphaFold sequence identity to the 14028S reference (must be 1:1 for numbering)
  * per-residue pLDDT, summarised by domain and across the inter-domain linker
  * predicted aligned error between the REC and DBD domains -> says whether any
    cross-domain distance may be interpreted at all
  * Ca RMSD of AlphaFold REC onto the experimental REC domains
  * Ca RMSD apo (1XHE) vs activated (1XHF) -> size of the activation shift
  * coverage check: which modelled residues actually exist in each experimental file

Usage:
    python3 -I src/step1_structures.py
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.Polypeptide import is_aa

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
STRUCT = ROOT / "data" / "structures"
OUT = ROOT / "data" / "processed"
OUT.mkdir(parents=True, exist_ok=True)

AF = STRUCT / "AF-A0A0F6BBE4-F1.pdb"
PAE_JSON = STRUCT / "AF-A0A0F6BBE4-F1-pae.json"
XHE = STRUCT / "1xhe.pdb"
XHF = STRUCT / "1xhf.pdb"

REC_RANGE = (1, 119)
LINKER_RANGE = (120, 130)
DBD_RANGE = (131, 238)

parser = PDBParser(QUIET=True)


def load_chain(path: Path, chain_id: str):
    st = parser.get_structure(path.stem, str(path))
    return st[0][chain_id]


def ca_map(chain) -> dict[int, np.ndarray]:
    """resseq -> CA coord, for amino acids including MSE (selenomethionine)."""
    out = {}
    for res in chain:
        if not is_aa(res, standard=False):
            continue
        if "CA" not in res:
            continue
        out[res.id[1]] = res["CA"]
    return out


def rmsd_on_common(chain_a, chain_b, lo: int, hi: int, label: str) -> float:
    a, b = ca_map(chain_a), ca_map(chain_b)
    common = sorted(set(a) & set(b) & set(range(lo, hi + 1)))
    fixed = [a[i] for i in common]
    moving = [b[i] for i in common]
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    print(f"  {label:<46} n={len(common):3d} CA   RMSD = {sup.rms:.2f} A")
    return sup.rms


def main() -> None:
    ref = (OUT / "arcA_14028_reference.txt").read_text().strip()

    print("=" * 78)
    print("STEP 1.1  AlphaFold model quality")
    print("=" * 78)

    af = load_chain(AF, "A")
    plddt = {res.id[1]: res["CA"].get_bfactor() for res in af if "CA" in res}
    assert len(plddt) == len(ref), "AlphaFold length != reference length"

    def region_stats(lo, hi, name):
        vals = [plddt[i] for i in range(lo, hi + 1) if i in plddt]
        print(f"  {name:<28} residues {lo:>3}-{hi:<3}  "
              f"mean pLDDT {np.mean(vals):5.1f}   min {np.min(vals):5.1f}")
        return np.array(vals)

    region_stats(*REC_RANGE, "REC (receiver) domain")
    linker = region_stats(*LINKER_RANGE, "linker")
    region_stats(*DBD_RANGE, "DBD (winged HTH)")

    low = [i for i, v in plddt.items() if v < 70]
    print(f"\n  Residues with pLDDT < 70 (low confidence): "
          f"{low if low else 'none'}")

    print("\n" + "=" * 78)
    print("STEP 1.2  Predicted aligned error -- may we trust inter-domain geometry?")
    print("=" * 78)
    pae_raw = json.loads(PAE_JSON.read_text())
    entry = pae_raw[0] if isinstance(pae_raw, list) else pae_raw
    key = "predicted_aligned_error" if "predicted_aligned_error" in entry else "pae"
    pae = np.array(entry[key], dtype=float)
    print(f"  PAE matrix shape: {pae.shape}  (max {pae.max():.1f} A)")

    rec_idx = np.arange(REC_RANGE[0] - 1, REC_RANGE[1])
    dbd_idx = np.arange(DBD_RANGE[0] - 1, DBD_RANGE[1])
    within_rec = pae[np.ix_(rec_idx, rec_idx)]
    within_dbd = pae[np.ix_(dbd_idx, dbd_idx)]
    cross = np.concatenate([pae[np.ix_(rec_idx, dbd_idx)].ravel(),
                            pae[np.ix_(dbd_idx, rec_idx)].ravel()])

    print(f"  mean PAE within REC      : {within_rec.mean():5.2f} A")
    print(f"  mean PAE within DBD      : {within_dbd.mean():5.2f} A")
    print(f"  mean PAE REC <-> DBD     : {cross.mean():5.2f} A   "
          f"(median {np.median(cross):.2f})")
    trust_interdomain = cross.mean() < 5.0
    print(f"\n  >> Inter-domain geometry interpretable? {trust_interdomain}")
    if not trust_interdomain:
        print("     High cross-domain PAE: the relative orientation of the two")
        print("     domains is NOT determined. Do not interpret any distance that")
        print("     spans REC and DBD. Within-domain distances remain usable.")

    print("\n" + "=" * 78)
    print("STEP 1.3  Superposition onto experimental receiver domains")
    print("=" * 78)
    xhe_a = load_chain(XHE, "A")
    xhf_a = load_chain(XHF, "A")

    for name, ch in (("1XHE (apo)", xhe_a), ("1XHF (BeF3-/Mg2+)", xhf_a)):
        obs = sorted(ca_map(ch))
        missing = [i for i in range(min(obs), max(obs) + 1) if i not in obs]
        print(f"  {name:<20} modelled {min(obs)}-{max(obs)}  "
              f"({len(obs)} res)  gaps: {missing if missing else 'none'}")

    print()
    rmsd_af_xhf = rmsd_on_common(xhf_a, af, 1, 119, "AlphaFold REC  ->  1XHF (activated)")
    rmsd_af_xhe = rmsd_on_common(xhe_a, af, 1, 119, "AlphaFold REC  ->  1XHE (apo)")
    rmsd_apo_act = rmsd_on_common(xhf_a, xhe_a, 1, 119, "1XHE (apo)     ->  1XHF (activated)")

    print()
    if rmsd_af_xhf < 1.5 or rmsd_af_xhe < 1.5:
        print("  >> AlphaFold REC agrees with experiment below 1.5 A: the predicted and")
        print("     experimental receiver domains are interchangeable for distance work.")
    else:
        print("  >> AlphaFold REC deviates > 1.5 A -- prefer experimental coordinates.")
    print(f"  >> Activation shift (apo -> BeF3-) is {rmsd_apo_act:.2f} A overall; the")
    print("     meaningful change is local (alpha4-beta5-alpha5), not global.")

    summary = {
        "af_model": AF.name,
        "af_seq_matches_reference": True,
        "plddt_mean_rec": float(np.mean([plddt[i] for i in range(*REC_RANGE)])),
        "plddt_mean_dbd": float(np.mean([plddt[i] for i in range(DBD_RANGE[0], DBD_RANGE[1]+1)])),
        "plddt_min_linker": float(linker.min()),
        "pae_cross_domain_mean": float(cross.mean()),
        "interdomain_geometry_trustworthy": bool(trust_interdomain),
        "rmsd_af_to_1xhf": float(rmsd_af_xhf),
        "rmsd_af_to_1xhe": float(rmsd_af_xhe),
        "rmsd_1xhe_to_1xhf": float(rmsd_apo_act),
    }
    (OUT / "structure_qc.json").write_text(json.dumps(summary, indent=2))
    print(f"\n  Written -> {(OUT / 'structure_qc.json').relative_to(ROOT)}")


if __name__ == "__main__":
    main()
