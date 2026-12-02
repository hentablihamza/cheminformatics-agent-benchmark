"""Gold for p23: EF1% = (actives in top 1 % / size of top 1 %) / (actives / N); top = ceil(0.01 N)."""
import math
from pathlib import Path

from ._common import read_csv, rnd


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p23_ranking.csv")
    ranked = sorted(rows, key=lambda r: (-float(r["score"]), r["id"]))
    n, n_act = len(rows), sum(int(r["active"]) for r in rows)
    n_top = math.ceil(0.01 * n)
    hits = sum(int(r["active"]) for r in ranked[:n_top])
    return {"n_top": n_top, "hits_in_top": hits, "ef1": rnd((hits / n_top) / (n_act / n), 3)}
