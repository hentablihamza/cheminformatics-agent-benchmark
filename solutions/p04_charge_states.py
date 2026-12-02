"""Gold for p04: fixed rule set "R74" (NOT a pKa prediction).

1. Neutralize every charge that can be neutralized (rdMolStandardize.Uncharger).
2. Ionize carboxylic acids  [CX3](=O)[OX2H1]  ->  carboxylate (O-).
3. Protonate aliphatic amines  [NX3;+0;!$(N-[!#1;!$([CX4])])]  (all heavy neighbours sp3 carbon) -> N+.
Amides, anilines, aromatic N, amidines and guanidines are left alone.
"""
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from ._common import mol, read_csv

ACID = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
AMINE = Chem.MolFromSmarts("[NX3;+0;!$(N-[!#1;!$([CX4])])]")
_UNCHARGER = rdMolStandardize.Uncharger(canonicalOrder=True)


def standardize(smiles):
    m = _UNCHARGER.uncharge(mol(smiles))
    m = Chem.MolFromSmiles(Chem.MolToSmiles(m))
    acid_o = [mt[2] for mt in m.GetSubstructMatches(ACID)]
    amine_n = [mt[0] for mt in m.GetSubstructMatches(AMINE)]
    rw = Chem.RWMol(m)
    for i in acid_o:
        rw.GetAtomWithIdx(i).SetFormalCharge(-1)
    for i in amine_n:
        rw.GetAtomWithIdx(i).SetFormalCharge(1)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return Chem.MolToSmiles(out)


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p04_charges.csv")
    return {"standardized": {r["id"]: standardize(r["smiles"]) for r in rows}}
