"""Gold for p11: molecules matching the SMARTS  c[SX4](=O)(=O)[NX3;H2]  (primary aryl sulfonamide)."""
from pathlib import Path

from rdkit import Chem

from ._common import load_mols

SMARTS = "c[SX4](=O)(=O)[NX3;H2]"


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    patt = Chem.MolFromSmarts(SMARTS)
    ids = sorted(r["id"] for r, m in zip(rows, mols) if m.HasSubstructMatch(patt))
    return {"n_matches": len(ids), "matching_ids": ids}
