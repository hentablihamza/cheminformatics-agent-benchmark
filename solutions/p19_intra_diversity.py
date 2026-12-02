"""Gold for p19: mean pairwise (1 - Tanimoto), Morgan r=2/2048 bits, within each set."""
from itertools import combinations
from pathlib import Path

from ._common import fp, mol, read_csv, rnd, tanimoto


def diversity(smiles):
    fps = [fp(mol(s)) for s in smiles]
    pairs = list(combinations(range(len(fps)), 2))
    return sum(1 - tanimoto(fps[i], fps[j]) for i, j in pairs) / len(pairs)


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p19_sets.csv")
    a = diversity([r["smiles"] for r in rows if r["set"] == "A"])
    b = diversity([r["smiles"] for r in rows if r["set"] == "B"])
    return {"diversity_A": rnd(a), "diversity_B": rnd(b), "more_diverse_set": "A" if a > b else "B"}
