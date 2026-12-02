"""Gold for p08: rotatable bonds, RDKit 'Strict' definition."""
from pathlib import Path

from rdkit.Chem import rdMolDescriptors

from ._common import load_mols


def n_rot(m):
    return rdMolDescriptors.CalcNumRotatableBonds(m, rdMolDescriptors.NumRotatableBondsOptions.Strict)


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    counts = {r["id"]: n_rot(m) for r, m in zip(rows, mols)}
    return {"rotatable_bonds": counts, "total": sum(counts.values())}
