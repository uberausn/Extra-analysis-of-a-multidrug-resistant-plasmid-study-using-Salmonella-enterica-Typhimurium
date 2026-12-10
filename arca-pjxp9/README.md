# ArcA binding-motif scan of the pJXP9 plasmid (BF527 final project)

Follow-up analysis to Cheng et al., *mSystems* 2024;9(11):e01197-24 (PMC11575406), in which the
244 kb IncHI2 multidrug-resistance plasmid pJXP9 was experimentally evolved in *Salmonella*
Typhimurium ATCC 14028 and the chromosomal gene *arcA* was repeatedly mutated.

**Question:** does the plasmid carry ArcA binding sites, and are they located in resistance (MDR)
regions or in conjugative-transfer regions, i.e. could ArcA regulate the plasmid directly?

**Short answer:** no hits in resistance genes or their promoter windows in any setting; only a weak,
multiple-testing-uncorrected cluster near transfer/partition genes (*trhF*, *parR/parM*, *htdA*).

## Run order (the number in each script name is the order it was run)

Run everything from the repository root. Scripts are numbered chronologically.

| # | Script | What it does | Main outputs (in `results/`) |
|---|--------|--------------|------------------------------|
| 00 | `scripts/00_gb_to_fasta.py` | GenBank -> FASTA of MK673549 | `data/MK673549.fasta` |
| 01 | `scripts/01_build_arca_motif.py` | RegulonDB ArcA sites -> PWM motifs (strong = C+S sites, all = C+S+W) | `motifs/arca_strong.meme`, `motifs/arca_all.meme` |
| 02 | `scripts/02_arca_scan.py` | FIMO scan (both strands) + gene-class mapping + 1 kb-block shuffle control; run 4x (2 motifs x p<1e-4, 1e-5) | `{strong,all}_{1e-4,1e-5}/hits.tsv, region_summary.tsv, hit_map.png` |
| 03 | `scripts/03_motif_shuffle_control.py` | Second control: 200 column-permuted motifs scanned on the real plasmid | `permctl_*.tsv` |
| 04 | `scripts/04_supplement_host_mutations.py` | Data S8/S9 host mutated genes + ArcA-regulon enrichment test | `supplement_data8/9.csv`, `regulon_enrichment.txt` |
| 05 | `scripts/05_plasmid_abundance.py` | Data S2/S3 per-gene plasmid abundance -> lost/retained regions by gene class | `plasmid_gene_abundance_with_classes.csv`, `plasmid_loss_map.png` |
| 06 | `scripts/06_promoter_scan.py` | Scan only 300 bp upstream of every CDS; enrichment per gene class | `promoter/promoter_hits_non_other.tsv` |
| 07 | `scripts/07_combined_hit_map.py` | Combined hit map for all 4 motif/cutoff settings | `hit_maps_all_cutoffs.png` |
| 08 | `scripts/08_plasmid_loss_by_treatment.py` | Plasmid loss heatmap per antibiotic treatment group | `plasmid_loss_by_treatment.png` |

Scripts 00 and 04 were originally run as inline commands and were consolidated into files so the
pipeline is fully reproducible; 05+ depend on `02_arca_scan.py` (imported for annotation/gene-class helpers).

```bash
pip install -r requirements.txt
python scripts/00_gb_to_fasta.py data/MK673549.gb data/MK673549.fasta
python scripts/01_build_arca_motif.py data/ArcA.csv data/MK673549.fasta results/motifs
for m in strong all; do for t in 1e-4 1e-5; do
  python scripts/02_arca_scan.py --gb data/MK673549.gb --motif results/motifs/arca_$m.meme \
         --thresh $t --n_shuffles 200 --seed 1 --out results/${m}_$t
done; done
python scripts/03_motif_shuffle_control.py data/MK673549.gb results/motifs/arca_strong.meme 1e-4 results/permctl_strong_1e-4.tsv 200
python scripts/03_motif_shuffle_control.py data/MK673549.gb results/motifs/arca_all.meme    1e-4 results/permctl_all_1e-4.tsv 200
python scripts/03_motif_shuffle_control.py data/MK673549.gb results/motifs/arca_all.meme    1e-5 results/permctl_all_1e-5.tsv 200
python scripts/04_supplement_host_mutations.py
python scripts/05_plasmid_abundance.py
python scripts/06_promoter_scan.py
python scripts/07_combined_hit_map.py
python scripts/08_plasmid_loss_by_treatment.py
```
Steps 03, 05 and 06 take a few minutes each.

## Input files (not included; place in `data/`)

| File | Source |
|------|--------|
| `data/MK673549.gb` | NCBI GenBank record MK673549 (pJXP9) |
| `data/ArcA.csv` | RegulonDB: ArcA transcription-factor binding sites, CSV export |
| `data/msystems.01197-24-s0002.xlsx` | Paper supplement, Data S1-S9 |

## Method notes

- **Motif:** 15-bp RegulonDB sites, deduplicated by coordinates (keeping highest confidence), oriented
  by iterative strand flipping; PWM pseudocount 0.5 x background (plasmid base composition).
  Strong = confidence C+S (39 sites); all = C+S+W (187 sites).
- **FIMO:** via `pymemesuite` (Python bindings), both strands, p < 1e-4 and 1e-5.
- **Gene classes** (keyword matching on GenBank annotation, priority transfer > resistance > mobile > metal):
  transfer 35 genes / 39.1 kb, mobile 26 / 20.3 kb, resistance 19 / 18.4 kb, metal 10 / 7.4 kb, other 147 / ~159.7 kb.
- **Controls:** (a) 200 x 1-kb-block shuffles of the plasmid; (b) 200 column-permuted motifs on the real
  plasmid. Empirical p = (1 + #controls >= observed) / (1 + 200). The shuffled-plasmid control is biased
  for AT-rich motifs, so the motif-permutation control is the more trustworthy one.
- **Multiple testing:** ~20 region tests, so nominal p ~0.01-0.05 does not survive correction.

## Caveats

- Motif is derived from *E. coli* K-12 ArcA sites (RegulonDB), not *Salmonella*.
- **Not recorded:** the RegulonDB release used for `ArcA.csv`, and the MEME Suite version bundled in
  `pymemesuite` 0.1.0a4. Fill these in before submission (RegulonDB release is shown on the download page).
- The real FIMO command line was not used (no network access to MEME Suite from the analysis environment);
  `pymemesuite` calls the same MEME Suite C code. Results were not cross-checked against the web FIMO.
- Step 04 uses an assumed genome size of 4,500 genes for the hypergeometric test. This re-run gives 11/243 (p=0.75, Data S8)
  and 12/164 (p=0.16, Data S9); earlier inline numbers (10/243, 11/164) used a regulon list differing by one gene. Neither is significant.
- Data S8/S9 list 38 *arcA* mutation hits vs 36 clones in paper Table S4; unresolved.
- Gene-loss patterns (step 05/08) are descriptive; IS26-mediated explanations are inference, not from the paper's data.

## Environment

Python 3.13, Biopython 1.88, pandas 3.0.5, numpy 2.5.3, matplotlib 3.11.2, scipy 1.18.1, pymemesuite 0.1.0a4.
