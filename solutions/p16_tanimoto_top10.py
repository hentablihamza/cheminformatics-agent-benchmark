"""Gold for p16: top 10 Tanimoto neighbours of D017 (gefitinib) in ml_set.csv (Morgan r=2, 2048 bits); ties by id."""
from pathlib import Path

from ._common import fp, load_mols, rnd, tanimoto

QUERY_ID = "D017"  # gefitinib


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "ml_set.csv")
    fps = [fp(m) for m in mols]
    q = next(i for i, r in enumerate(rows) if r["id"] == QUERY_ID)
    sims = [(tanimoto(fps[q], fps[i]), rows[i]["id"]) for i in range(len(rows)) if i != q]
    sims.sort(key=lambda t: (-round(t[0], 6), t[1]))
    top = sims[:10]
    return {"query_id": rows[q]["id"], "top10_ids": [t[1] for t in top],
            "similarities": {t[1]: rnd(t[0]) for t in top}}
