"""Gold for p02: canonicalize a SMILES list and count duplicates collapsed."""
from pathlib import Path

from ._common import canon, read_csv


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p02_smiles.csv")
    unique = sorted({canon(r["smiles"]) for r in rows})
    return {"n_input": len(rows), "n_unique": len(unique),
            "duplicates_collapsed": len(rows) - len(unique), "unique_smiles": unique}
