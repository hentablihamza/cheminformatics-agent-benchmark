"""Gold for p15: molecules containing each named reactive group (SMARTS fixed below)."""
from pathlib import Path

from rdkit import Chem

from ._common import load_mols

GROUPS = {
    "aldehyde": "[CX3H1](=O)[#6]",
    "acyl_halide": "[CX3](=O)[F,Cl,Br,I]",
    "epoxide": "[C;r3]1[O;r3][C;r3]1",
    "isothiocyanate": "[NX2]=C=S",
    "michael_acceptor": "[C;!a]=[C;!a][C;!a]=[OX1]",
}


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "p15_reactive_set.csv")
    out = {}
    for name, sma in GROUPS.items():
        patt = Chem.MolFromSmarts(sma)
        out[name] = sorted(r["id"] for r, m in zip(rows, mols) if m.HasSubstructMatch(patt))
    return {"groups": out}
