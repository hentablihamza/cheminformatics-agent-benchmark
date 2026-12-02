"""Gold for p03: parent = largest fragment by heavy-atom count (tie: smaller canonical SMILES)."""
from pathlib import Path

from rdkit import Chem

from ._common import mol, read_csv


def parent(smiles):
    frags = Chem.GetMolFrags(mol(smiles), asMols=True)
    best = min(frags, key=lambda f: (-f.GetNumHeavyAtoms(), Chem.MolToSmiles(f)))
    return Chem.MolToSmiles(best)


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p03_salts.csv")
    return {"parents": {r["id"]: parent(r["smiles"]) for r in rows}}
