# Data provenance

Everything in this folder is tiny (tens to a few hundred rows) and committed in the repository, so the
benchmark needs no downloads and no network access. All files are rebuilt deterministically by
`python tools/build_data.py` from structures written out by hand in that script.

## Sources

- **Drugs and metabolites** (`drugs.csv` and the molecules derived from it): well-known public drug and
  metabolite structures, written by hand as SMILES and checked with RDKit. Many of these structures also
  appear in ChEMBL (EMBL-EBI, <https://www.ebi.ac.uk/chembl/>, CC BY-SA 3.0); attribution: *ChEMBL, EMBL-EBI*.
  No ChEMBL web service or bulk download is used at build time.
- **Reactive and assay-interference examples** (`p13_pains_set.csv`, `p15_reactive_set.csv`): textbook
  structures (rhodanines, quinones, azo dyes, aldehydes, epoxides, ...).
- **Enumerated analogues** (`ml_set.csv`, `p14_cluster.csv`, `p20_series.csv`): small series built by attaching
  a short list of substituents to six simple cores (benzene, naphthalene, pyridine, indole,
  4-anilinoquinazoline, benzanilide).
- **Synthetic parts**: the invalid molecules in `p01_mols.sdf` (valence violations), the salt forms in
  `p03_salts.csv`, the charge states in `p04_charges.csv`, the registration flags in `p05_chiral.csv`, the
  random split in `p21_given_split.csv`, the scores in `p23_ranking.csv` and the leaky columns in
  `p25_leak.csv`. They are made up for the tasks.
- **Labels**: the `label` column of `ml_set.csv` is a toy endpoint (Crippen cLogP >= 2.5), not biological
  activity. It exists so the modelling tasks have a deterministic, learnable target.

## Files

| File | Rows | Used by |
|---|---|---|
| `drugs.csv` | 63 | p06-p13 (descriptors, SMARTS), p18 |
| `ml_set.csv` | 146 | p16, p17, p21, p22, p24 |
| `p01_mols.sdf` | 36 | p01 |
| `p02_smiles.csv` | 51 | p02 |
| `p03_salts.csv` | 18 | p03 |
| `p04_charges.csv` | 25 | p04 |
| `p05_chiral.csv` | 20 | p05 |
| `p13_pains_set.csv` | 40 | p13 |
| `p14_cluster.csv` | 8 | p14 |
| `p15_reactive_set.csv` | 40 | p15 |
| `p18_queries.csv` | 12 | p18 |
| `p19_sets.csv` | 38 | p19 |
| `p20_series.csv` | 36 | p20 |
| `p21_given_split.csv` | 146 | p21 |
| `p23_ranking.csv` | 300 | p23 |
| `p25_leak.csv` | 155 | p25 |
