"""Gold for p01: molecules in the SDF that fail RDKit sanitization (valence checks)."""
from pathlib import Path

from rdkit import Chem

from ._common import RDLogger  # noqa: F401  (silences RDKit logging)


def solve(data_dir):
    suppl = Chem.SDMolSupplier(str(Path(data_dir) / "p01_mols.sdf"), sanitize=False)
    failed, total = [], 0
    for m in suppl:
        total += 1
        try:
            Chem.SanitizeMol(m)
        except Exception:
            failed.append(m.GetProp("_Name"))
    return {"n_total": total, "n_failed": len(failed), "failed_ids": sorted(failed)}
