"""Gold for p18: nearest reference molecule (Morgan r=2/2048, Tanimoto) per query; ties by id."""
from pathlib import Path

from ._common import fp, load_mols, rnd, tanimoto


def solve(data_dir):
    d = Path(data_dir)
    qrows, qmols = load_mols(d / "p18_queries.csv")
    rrows, rmols = load_mols(d / "drugs.csv")
    rfps = [fp(m) for m in rmols]
    nearest, sim = {}, {}
    for r, m in zip(qrows, qmols):
        f = fp(m)
        best = min(((-round(tanimoto(f, g), 6), rr["id"], tanimoto(f, g)) for rr, g in zip(rrows, rfps)))
        nearest[r["id"]], sim[r["id"]] = best[1], rnd(best[2])
    return {"nearest_id": nearest, "similarity": sim}
