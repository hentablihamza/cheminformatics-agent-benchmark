"""Gold for p20: analogue pairs that differ by exactly one substituent (single-cut rule).

Rule: cut one acyclic single bond (not to H). The larger fragment is the *constant* part (it must
contain a ring), the smaller one the *variable* part (1-8 heavy atoms). Two molecules form a pair
if they share the same constant part (canonical SMILES with the attachment point marked) and have
different variable parts.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path

from rdkit import Chem

from ._common import load_mols

MAX_VARIABLE = 8


def cuts(m):
    out = set()
    for b in m.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        frag = Chem.FragmentOnBonds(m, [b.GetIdx()], addDummies=True, dummyLabels=[(1, 1)])
        parts = Chem.GetMolFrags(frag, asMols=True)
        if len(parts) != 2:
            continue
        parts = sorted(parts, key=lambda p: (-p.GetNumHeavyAtoms(), Chem.MolToSmiles(p)))
        const, var = parts
        n_var = var.GetNumHeavyAtoms() - 1  # minus the dummy atom
        if const.GetRingInfo().NumRings() == 0 or not 1 <= n_var <= MAX_VARIABLE:
            continue
        out.add((Chem.MolToSmiles(const), Chem.MolToSmiles(var)))
    return out


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "p20_series.csv")
    by_const = defaultdict(lambda: defaultdict(set))
    for r, m in zip(rows, mols):
        for const, var in cuts(m):
            by_const[const][var].add(r["id"])
    pairs = set()
    for variants in by_const.values():
        for (v1, ids1), (v2, ids2) in combinations(sorted(variants.items()), 2):
            for a in ids1:
                for b in ids2:
                    if a != b:
                        pairs.add(tuple(sorted((a, b))))
    pairs = sorted(pairs)
    return {"n_pairs": len(pairs), "pairs": [list(p) for p in pairs]}
