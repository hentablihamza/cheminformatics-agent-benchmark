"""Gold for p06: MW, Crippen cLogP, TPSA, HBD, HBA and Lipinski pass count (0 violations)."""
from pathlib import Path

from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

from ._common import load_mols, rnd


def props(m):
    return {"mw": rnd(Descriptors.MolWt(m)), "clogp": rnd(Crippen.MolLogP(m)),
            "tpsa": rnd(rdMolDescriptors.CalcTPSA(m)),
            "hbd": Lipinski.NumHDonors(m), "hba": Lipinski.NumHAcceptors(m)}


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    table = {r["id"]: props(m) for r, m in zip(rows, mols)}
    passed = sum(1 for p in table.values()
                 if p["mw"] <= 500 and p["clogp"] <= 5 and p["hbd"] <= 5 and p["hba"] <= 10)
    return {"properties": table, "lipinski_pass_count": passed}
