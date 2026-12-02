"""Gold for p13: RDKit FilterCatalog PAINS (A+B+C); subfamily = the catalog entry description."""
from collections import Counter
from pathlib import Path

from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

from ._common import load_mols


def solve(data_dir):
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    cat = FilterCatalog(params)
    rows, mols = load_mols(Path(data_dir) / "p13_pains_set.csv")
    hits = {}
    for r, m in zip(rows, mols):
        d = sorted({e.GetDescription() for e in cat.GetMatches(m)})
        if d:
            hits[r["id"]] = d
    counts = Counter(d for v in hits.values() for d in v)
    return {"n_flagged": len(hits), "flagged_ids": sorted(hits), "hits": hits,
            "subfamily_counts": dict(sorted(counts.items()))}
