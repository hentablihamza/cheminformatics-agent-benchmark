# cheminformatics-agent-benchmark

A small, **deterministic, code-graded benchmark for AI agents doing real cheminformatics work**. It has 25 tasks in five families of five. Every task gives the agent a few tiny input files and a precise prompt, and every grader is plain Python that compares the agent's answer to a gold answer within a stated tolerance, or diffs an ID set. There is no LLM judge anywhere, so a score is reproducible and auditable.

The tasks are the small jobs that quietly go wrong in practice: counting molecules that fail valence checks, treating a salt as the parent, using the wrong rotatable-bond definition, computing a metric on the wrong split, or missing duplicate structures across train and test. The scorecard shows which kind of job an agent breaks on.

## How it works

```
tasks/      one YAML per task: prompt, input files, gold path, difficulty tier, category tag, scoring spec + tolerances
data/       tiny public inputs (a few dozen to ~300 rows each); see data/DATA.md
gold/       expected answers, one JSON per task
solutions/  one reference script per task that REGENERATES its gold answer from data/ (golds are never hand-typed)
graders/    one scoring module per task family + a shared interface (graders/base.py)
runner/     runs any agent over the suite and writes a JSON scorecard; ships a baseline and a null agent
results/    scorecards
tools/      data builder and a grader self-test
```

Everything is pinned (`requirements.txt`, RDKit `2026.09.3`), every random state is fixed, and fingerprint parameters, `rdFMCS` parameters and timeouts are written into each task prompt. CI runs offline.

## Results

Scorecards are in [`results/`](results/). Environment: Python 3.11.18, RDKit 2026.09.3.

| Family | Baseline passed | Baseline mean score | Null agent passed |
|---|---|---|---|
| 1. Parsing & sanitization | 5/5 | 100% | 0/5 |
| 2. Descriptors & properties | 5/5 | 100% | 0/5 |
| 3. Substructure & filtering | 5/5 | 100% | 0/5 |
| 4. Similarity & clustering | 5/5 | 100% | 0/5 |
| 5. Modelling & evaluation | 5/5 | 100% | 0/5 |
| **All** | **25/25** | **100%** | **0/25** |

- **Baseline** (`python -m runner.baseline`) is a plain RDKit / scikit-learn script, one function per task, taken from the same reference code that generates the gold files. It is a **sanity check of the graders and of the I/O contract, not a model**: it must score about 100%. It does not measure any AI agent.
- **Null agent** writes an empty answer and must score 0, which shows the graders cannot be satisfied by doing nothing.
- `python -m tools.check_graders` also corrupts every gold field in turn and checks that the grader rejects it.

Scorecards for real agents are added by running the runner with that agent's command (see below).

## The 25 tasks

### 1. Parsing & sanitization

| Task | What the agent must do | Tier | Category |
|---|---|---|---|
| `p01_sdf_valence` | Count SDF molecules failing sanitization | easy | sanitization |
| `p02_canonicalize` | Canonicalize a SMILES list and count collapsed duplicates | easy | canonicalization |
| `p03_strip_salts` | Strip salts and report the parent | medium | salt-stripping |
| `p04_charge_states` | Standardize charge states with a fixed pH 7.4-style rule set | hard | protonation-state |
| `p05_chiral_flag` | Flag chiral entries with no explicit stereocentre | medium | stereochemistry |

### 2. Descriptors & properties

| Task | What the agent must do | Tier | Category |
|---|---|---|---|
| `p06_lipinski` | MW/cLogP/TPSA/HBD/HBA and Lipinski pass count | easy | descriptors |
| `p07_scaffolds` | Bemis-Murcko scaffold statistics | medium | scaffolds |
| `p08_rotatable_bonds` | Rotatable bonds under one stated definition | medium | rotatable-bond-definition |
| `p09_qed_top5` | Top five molecules by QED | medium | drug-likeness |
| `p10_property_box` | Flag compounds outside a property box | medium | property-filter |

### 3. Substructure & filtering

| Task | What the agent must do | Tier | Category |
|---|---|---|---|
| `p11_smarts_match` | Run a given SMARTS over a library | easy | smarts |
| `p12_pharmacophore` | Pharmacophore feature counts per family | medium | pharmacophore |
| `p13_pains` | PAINS filter with hits by subfamily | hard | pains |
| `p14_mcs` | Largest common substructure of a cluster | hard | mcs |
| `p15_reactive_groups` | Identify molecules with named reactive groups | medium | reactive-groups |

### 4. Similarity & clustering

| Task | What the agent must do | Tier | Category |
|---|---|---|---|
| `p16_tanimoto_top10` | Top 10 Tanimoto neighbours of a query | easy | similarity-search |
| `p17_butina_clusters` | Butina clustering at a distance threshold | medium | clustering |
| `p18_nearest_neighbour` | Nearest neighbour per query in a reference set | medium | similarity-search |
| `p19_intra_diversity` | Mean intra-set diversity of two sets | easy | diversity |
| `p20_matched_pairs` | Detect analogue pairs differing by one substituent | hard | matched-pairs |

### 5. Modelling & evaluation

| Task | What the agent must do | Tier | Category |
|---|---|---|---|
| `p21_scaffold_split` | Scaffold split and train/test scaffold overlap | hard | split-hygiene |
| `p22_scaffold_auc` | Baseline model ROC-AUC on the scaffold split | hard | model-evaluation |
| `p23_enrichment_factor` | EF1% for a given ranking | medium | enrichment |
| `p24_random_vs_scaffold` | How much a random split inflates performance | hard | split-hygiene |
| `p25_label_leakage` | Detect label leakage in a supplied dataset | hard | leakage |

Tiers: **easy** = one library call, **medium** = several steps or a definition that must be followed exactly, **hard** = a pipeline where a silent mistake is easy.

## Failure taxonomy

The category tag on each task, and the per-category numbers in every scorecard (`summary.by_category`), point at these recurring failure modes:

| Failure mode | Typical symptom | Tasks that expose it |
|---|---|---|
| Silent protonation / tautomer / charge-state mistakes | Charged forms treated as different molecules, or the rule set improvised instead of followed | `p04_charge_states`, `p02_canonicalize`, `p25_label_leakage` |
| Salts treated as the parent | Counter-ions or solvent reported instead of the active fragment; parent neutralized when told not to | `p03_strip_salts` |
| Sanitization failures swallowed | Invalid structures silently dropped (`None`) instead of counted | `p01_sdf_valence` |
| Stereo confusion | A chiral flag trusted without an explicit stereocentre, or double-bond stereo counted as a centre | `p05_chiral_flag` |
| Descriptor definition mismatch | Rotatable bonds under a different (Default/NonStrict) definition, wrong cLogP or HBD/HBA model | `p06_lipinski`, `p08_rotatable_bonds`, `p10_property_box` |
| Fingerprint / similarity parameter drift | Different radius, bit length or tie-break, giving a different neighbour list | `p16_tanimoto_top10`, `p17_butina_clusters`, `p18_nearest_neighbour`, `p19_intra_diversity` |
| SMARTS and substructure precision | Over- or under-matching (aromatic vs aliphatic, implicit hydrogens) | `p11_smarts_match`, `p13_pains`, `p15_reactive_groups` |
| Metrics on the wrong split | Random split reported as if it were a scaffold split; train/test scaffold overlap not checked | `p21_scaffold_split`, `p22_scaffold_auc`, `p24_random_vs_scaffold` |
| Leakage | Duplicate structures across train/test, or a column that nearly equals the label | `p25_label_leakage` |
| Wrong metric definition | EF with the wrong denominator, top-1% rounded the wrong way | `p23_enrichment_factor` |

## The runner I/O contract

For each task the runner creates an empty work directory `W`, copies the task's input files into it (flat, original file names) and writes `W/task.json`:

```json
{"id": "p01_sdf_valence", "family": "parsing", "title": "...", "prompt": "...",
 "inputs": ["p01_mols.sdf"], "answer_file": "answer.json"}
```

It then runs your agent command with `W` appended as the last argument:

```
<agent command> W
```

The agent reads `W/task.json` and the input files, and must write a JSON object to `W/answer.json` using the keys named in the prompt, then exit with status 0. The agent never sees gold files, tolerances or graders. A missing or invalid answer file, a non-zero exit code or a timeout scores 0. Answers are graded by the family grader using the scoring list in the task YAML; a task passes only if every scored field passes, and its score is the mean of its field scores.

Scoring modes (see `graders/base.py`): `number` (absolute/relative tolerance), `exact`, `smiles` (canonical SMILES equality), `smiles_set`, `id_set` (exact set equality, or Jaccard with a minimum), `ordered_list`, `dict_number`, `dict_exact`, `dict_smiles`, `dict_set`, `table_number` (per-column tolerance), `pair_set` (unordered pairs).

## Run it

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# baseline (should pass 25/25) and the negative control
python -m runner.run --agent "python -m runner.baseline" --out results/baseline.json
python -m runner.run --agent "python -m runner.null_agent" --out results/null_agent.json

# your own agent: any command that takes the work directory as its last argument
python -m runner.run --agent "python my_agent.py" --name my-agent-v1 --out results/my-agent-v1.json
python -m runner.run --agent "python my_agent.py" --only p01_sdf_valence p06_lipinski   # a subset

# checks that CI runs
python -m solutions.regenerate_all --out /tmp/gold_regen && diff -r gold /tmp/gold_regen
python -m tools.check_graders
```

## Add a task

1. Put any new tiny input in `data/` (and record it in `data/DATA.md`); `tools/build_data.py` is the place to generate it deterministically.
2. Write `solutions/<id>.py` with `solve(data_dir) -> dict` that computes the answer from the files in `data_dir`.
3. Write `tasks/<id>.yaml` with `id`, `family`, `title`, `tier` (easy/medium/hard), `category`, `prompt` (state every definition, parameter and tie-break), `inputs`, `answer_file: answer.json`, `gold: gold/<id>.json` and a `scoring` list (key, mode, tolerance).
4. Run `python -m solutions.regenerate_all` to create the gold file, then `python -m runner.run --agent "python -m runner.baseline"` and `python -m tools.check_graders`. The baseline must still pass and the corrupted answers must fail.
5. Add the task to the table above.

A task is only acceptable if the prompt is unambiguous: two correct implementations of the prompt must give the same gold answer within the stated tolerance.

## Notes and limitations

- The inputs are deliberately tiny so the whole suite runs in seconds. The labels in `ml_set.csv` are a toy endpoint (cLogP threshold), so the modelling tasks test split and evaluation hygiene, not predictive chemistry.
- `p04_charge_states` uses a fixed, documented rule set that imitates physiological charge states. It is not a pKa predictor.
- Gold answers depend on the pinned RDKit / scikit-learn versions; CI regenerates and diffs them on every push.

## Author

**Hamza Hentabli, Ph.D.** - AI/ML for drug discovery and cheminformatics.

- Google Scholar: <https://scholar.google.com/citations?user=-7dUlnMAAAAJ>
- ORCID: <https://orcid.org/0000-0002-9530-2815>
- LinkedIn: <https://www.linkedin.com/in/hentabli-hamza/>

If you use this benchmark, please cite it with the metadata in [`CITATION.cff`](CITATION.cff).
