"""Gold for p07: Bemis-Murcko scaffold statistics (acyclic molecules have no scaffold)."""
from collections import Counter
from pathlib import Path

from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

from ._common import load_mols


def scaffold(m):
    return MurckoScaffold.MurckoScaffoldSmiles(mol=m)  # "" for acyclic molecules


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "drugs.csv")
    scafs = [scaffold(m) for m in mols]
    cyclic = [s for s in scafs if s]
    counts = Counter(cyclic)
    top = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[0]
    generic = {Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(Chem.MolFromSmiles(s))) for s in set(cyclic)}
    return {"n_scaffolds": len(counts), "n_acyclic": len(scafs) - len(cyclic),
            "n_generic_scaffolds": len(generic),
            "most_common_scaffold": top[0], "most_common_count": top[1]}
