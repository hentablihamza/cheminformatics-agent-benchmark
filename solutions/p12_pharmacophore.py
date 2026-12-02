"""Gold for p12: RDKit BaseFeatures.fdef feature counts per family."""
import os
from pathlib import Path

from rdkit import RDConfig
from rdkit.Chem import ChemicalFeatures

from ._common import load_mols

FAMILIES = ["Donor", "Acceptor", "Aromatic", "Hydrophobe", "PosIonizable", "NegIonizable"]


def solve(data_dir):
    factory = ChemicalFeatures.BuildFeatureFactory(os.path.join(RDConfig.RDDataDir, "BaseFeatures.fdef"))
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    table = {}
    for r, m in zip(rows, mols):
        counts = dict.fromkeys(FAMILIES, 0)
        for f in factory.GetFeaturesForMol(m):
            if f.GetFamily() in counts:
                counts[f.GetFamily()] += 1
        table[r["id"]] = counts
    return {"feature_counts": table}
