"""Gold for p09: five highest QED (Bickerton et al., RDKit default weights); ties by canonical SMILES."""
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import QED

from ._common import load_mols, rnd


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    scored = [(QED.qed(m), Chem.MolToSmiles(m), r["id"]) for r, m in zip(rows, mols)]
    scored.sort(key=lambda t: (-round(t[0], 6), t[1]))
    top = scored[:5]
    return {"top5_ids": [t[2] for t in top], "qed": {t[2]: rnd(t[0]) for t in top}}
