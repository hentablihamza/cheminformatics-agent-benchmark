"""Gold for p14: maximum common substructure of the cluster, fixed rdFMCS parameters.

atomCompare=Elements, bondCompare=Order, ringMatchesRingOnly=True, completeRingsOnly=True, timeout=10 s.
"""
from pathlib import Path

from rdkit.Chem import rdFMCS

from ._common import load_mols


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "p14_cluster.csv")
    res = rdFMCS.FindMCS(mols, atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareOrder,
                         ringMatchesRingOnly=True, completeRingsOnly=True, timeout=10)
    assert not res.canceled, "MCS hit the timeout; gold would not be deterministic"
    return {"n_molecules": len(mols), "mcs_atoms": res.numAtoms, "mcs_bonds": res.numBonds}
