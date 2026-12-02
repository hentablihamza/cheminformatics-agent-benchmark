"""Gold for p10: compounds outside the box
150 <= MW <= 500, -0.5 <= cLogP <= 4.0, TPSA <= 110, HBD <= 3, rotatable bonds (Strict) <= 8."""
from pathlib import Path

from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

from ._common import load_mols


def violations(m):
    mw, logp = Descriptors.MolWt(m), Crippen.MolLogP(m)
    v = []
    if not 150 <= mw <= 500:
        v.append("mw")
    if not -0.5 <= logp <= 4.0:
        v.append("clogp")
    if rdMolDescriptors.CalcTPSA(m) > 110:
        v.append("tpsa")
    if Lipinski.NumHDonors(m) > 3:
        v.append("hbd")
    if rdMolDescriptors.CalcNumRotatableBonds(m, rdMolDescriptors.NumRotatableBondsOptions.Strict) > 8:
        v.append("rotb")
    return v


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    viol = {r["id"]: violations(m) for r, m in zip(rows, mols)}
    viol = {k: v for k, v in viol.items() if v}
    return {"n_outside": len(viol), "outside_ids": sorted(viol), "violations": viol}
