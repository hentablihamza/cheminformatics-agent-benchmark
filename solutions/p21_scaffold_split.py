"""Gold for p21: deterministic 80/20 scaffold split + scaffold overlap of a supplied random split.

Groups = Murcko scaffold SMILES ("" for acyclic). Groups sorted by (size desc, first row index);
each group goes to train if it still fits in the 80 % budget, else to test (DeepChem-style).
"""
from collections import defaultdict
from pathlib import Path

from rdkit.Chem.Scaffolds import MurckoScaffold

from ._common import load_mols, read_csv


def scaffold_split(rows, mols, frac_train=0.8):
    groups = defaultdict(list)
    for i, m in enumerate(mols):
        groups[MurckoScaffold.MurckoScaffoldSmiles(mol=m)].append(i)
    ordered = sorted(groups.values(), key=lambda g: (-len(g), g[0]))
    budget, train, test = frac_train * len(rows), [], []
    for g in ordered:
        (train if len(train) + len(g) <= budget else test).extend(g)
    return sorted(train), sorted(test)


def scaffolds_of(mols, idx):
    return {MurckoScaffold.MurckoScaffoldSmiles(mol=mols[i]) for i in idx}


def solve(data_dir):
    d = Path(data_dir)
    rows, mols = load_mols(d / "ml_set.csv")
    train, test = scaffold_split(rows, mols)
    given = {r["id"]: r["split"] for r in read_csv(d / "p21_given_split.csv")}
    g_train = [i for i, r in enumerate(rows) if given[r["id"]] == "train"]
    g_test = [i for i, r in enumerate(rows) if given[r["id"]] == "test"]
    return {
        "n_train": len(train), "n_test": len(test),
        "test_ids": [rows[i]["id"] for i in test],
        "n_scaffolds_total": len(scaffolds_of(mols, range(len(rows)))),
        "scaffold_overlap_scaffold_split": len(scaffolds_of(mols, train) & scaffolds_of(mols, test)),
        "scaffold_overlap_given_split": len(scaffolds_of(mols, g_train) & scaffolds_of(mols, g_test)),
    }
