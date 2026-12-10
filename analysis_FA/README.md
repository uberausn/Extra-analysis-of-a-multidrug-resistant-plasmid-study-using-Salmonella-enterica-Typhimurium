# Structural analysis of parallel *arcA* mutations in plasmid-adapted *Salmonella*

BF527 group project. Where do the parallel *arcA* mutations recovered by
Cheng et al. (2025) sit on the ArcA protein?

This folder currently holds five scripts covering the data-curation and
structural-mapping stages of that question, plus a figure-rendering script
for the resulting table. There is no null-model, conservation, or combined
figure step in this folder yet — just steps 0–3 and a table figure.

---

## Quick start

There is no `environment.yml` or `run_all.sh` here — each script is run by
hand, in order, with plain `python3`:

```bash
pip install biopython python-docx numpy matplotlib
python3 step0_mutation_table.py
python3 step1_structures.py
python3 step2_landmarks.py
python3 step3_map_measure.py
python3 step7c_table_figure.py
```

### Directory layout the scripts expect

Each script resolves its input/output paths relative to its own location,
**two levels up** (`Path(__file__).resolve().parent.parent`, or
`parents[1]` in `step7c_table_figure.py`). That means they expect to sit
inside a subfolder (e.g. `src/`) of a project directory that also contains:

```
data/raw/          arcA_14028.fasta, arcA_ecoli_P0A9Q1.fasta,
                    msystems.01197-24-s0001.docx (Table S4)
data/structures/   1xhe.pdb, 1xhf.pdb, 1gxp.pdb,
                    AF-A0A0F6BBE4-F1.pdb, AF-A0A0F6BBE4-F1-pae.json
data/processed/    intermediate CSV/JSON written by steps 0-3
results/tables/    mutation_structural_measurements.csv (step 3)
results/figures/   results3_table.png (step7c)
```

None of `data/` or `results/` is committed to this repo yet, and the scripts
are currently placed directly in `analysis_FA/` rather than in a `src/`
subfolder — so running them as-is will look for `data/` one level **above**
`analysis_FA/`, not inside it. Adjust the scripts' location (or the `ROOT`
line at the top of each file) to match wherever you keep the inputs.

---

## Data the scripts read

| File | Used by | Source |
|---|---|---|
| `arcA_14028.fasta` | step 0 | NCBI protein `ACY91847.1` — ArcA from the ATCC 14028S chromosome CP001363, the reference Cheng et al. mapped reads against |
| `arcA_ecoli_P0A9Q1.fasta` | step 0 | UniProt `P0A9Q1` — *E. coli* K-12 ArcA, which carries the functional annotation |
| `msystems.01197-24-s0001.docx` | step 0 | Europe PMC REST, `PMC11575406` supplementary file. Table S4 (the mutation table) is table index 3 in the `.docx` |
| `1xhe.pdb` | step 1 | RCSB — *E. coli* ArcA receiver domain, apo, 2.50 Å |
| `1xhf.pdb` | steps 1-3 | RCSB — same domain with BeF₃⁻ + Mg²⁺, 2.15 Å. **Every REC-domain measurement is made on chain A of this structure** |
| `1gxp.pdb` | step 3 | RCSB — PhoB DBD bound to DNA; the template for transferring DNA-contacting positions (32% identity, flagged as weak) |
| `AF-A0A0F6BBE4-F1.pdb` / `-pae.json` | steps 1-3 | AlphaFold DB, v4 file revision of the 2022-06-01 Monomer v2.0 prediction |

---

## Scripts

Run in order; each one reads what the previous ones wrote.

| Script | Reads | Writes |
|---|---|---|
| `step0_mutation_table.py` | Table S4, both sequences | `arca_mutations.csv`, `arcA_14028_reference.txt` |
| `step1_structures.py` | PDB files, AlphaFold PAE, step 0's reference txt | `structure_qc.json` |
| `step2_landmarks.py` | 1XHF ligands, step 0's mutation CSV | `landmarks.json` |
| `step3_map_measure.py` | step 0, 1XHF, 1GXP, the AlphaFold model, `landmarks.json` | `mutation_structural_measurements.csv` |
| `step7c_table_figure.py` | step 3's CSV | `results3_table.png` |

**What each one does:**

- **`step0_mutation_table.py`** — pairwise-aligns the Salmonella and *E. coli*
  ArcA sequences to confirm the numbering offset is zero, parses Table S4 out
  of the supplementary `.docx`, and validates every reported wild-type residue
  against the 14028S reference.
- **`step1_structures.py`** — quality-checks the structural inputs: AlphaFold
  per-residue pLDDT, predicted aligned error between the REC and DBD domains
  (to decide whether inter-domain distances can be trusted at all), and Cα
  RMSD between the AlphaFold model and the experimental apo/activated
  structures.
- **`step2_landmarks.py`** — derives the functional landmarks used for
  distance measurements from 1XHF chain A: the BeF₃⁻ and Mg²⁺ contact shells,
  the switch Thr/Tyr residues (identified by proximity, not assumed), the
  α4-β5-α5 dimer face, and the observed chain A/B dimer interface.
- **`step3_map_measure.py`** — for every mutated position, measures
  minimum heavy-atom distances to each landmark (D54, BeF₃⁻, Mg²⁺, the switch
  residues, the dimer partner) and relative solvent accessibility (RSA),
  measuring REC-domain positions on 1XHF and DBD-domain positions on the
  AlphaFold model. DNA-contacting DBD residues are transferred from PhoB
  (1GXP) by alignment. No distance is computed across the REC/DBD domain
  boundary, per the step 1 PAE result.
- **`step7c_table_figure.py`** — renders the Results 3 measurement table as a
  standalone figure, re-reading `mutation_structural_measurements.csv` and
  failing loudly if any printed distance or RSA value has drifted from it.

### Places the code fails loudly on purpose

- **`step0_mutation_table.py:116`** — stops if the two sequences align with any
  indel, because residue numbering would no longer transfer.
- **`step1_structures.py:87`** — asserts the AlphaFold model is the same length
  as the reference sequence.
- **`step7c_table_figure.py:162`** — re-reads the CSV and raises if any value
  hard-coded in the figure's row data no longer matches it.

---

## Determinism

None of these five scripts uses randomness or makes network calls at
runtime, so given the same input files they produce identical output CSVs,
JSON, and PNG on every run.
