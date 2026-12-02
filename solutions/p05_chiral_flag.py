"""Gold for p05: chiral_flag == 1 but no explicitly specified stereocentre."""
from pathlib import Path

from rdkit import Chem

from ._common import mol, read_csv


def has_explicit_stereocentre(smiles):
    return len(Chem.FindMolChiralCenters(mol(smiles), includeUnassigned=False, useLegacyImplementation=False)) > 0


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p05_chiral.csv")
    flagged = sorted(r["id"] for r in rows
                     if r["chiral_flag"] == "1" and not has_explicit_stereocentre(r["smiles"]))
    return {"n_flagged": len(flagged), "flagged_ids": flagged}
