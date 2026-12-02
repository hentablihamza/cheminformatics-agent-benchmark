"""Gold for p17: Butina clustering, Morgan r=2/2048 bits, Tanimoto distance cutoff 0.6."""
from pathlib import Path

from rdkit import DataStructs
from rdkit.ML.Cluster import Butina

from ._common import fp, load_mols

CUTOFF = 0.6


def solve(data_dir):
    rows, mols = load_mols(Path(data_dir) / "ml_set.csv")
    fps = [fp(m) for m in mols]
    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1 - s for s in sims)
    clusters = Butina.ClusterData(dists, len(fps), CUTOFF, isDistData=True)
    sizes = sorted((len(c) for c in clusters), reverse=True)
    return {"n_molecules": len(fps), "n_clusters": len(clusters),
            "n_singletons": sum(1 for s in sizes if s == 1), "largest_cluster_size": sizes[0]}
