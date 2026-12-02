"""Gold for p25: leakage audit of a supplied train/test table.

* duplicate_pairs: [train_id, test_id] with the same canonical (isomeric) SMILES.
* n_test_rows_leaked: test rows whose structure also occurs in train.
* leaky_columns: numeric feature columns whose single-feature ROC-AUC against `label`
  is >= 0.95 or <= 0.05 (a column that alone almost determines the label).
"""
from pathlib import Path

from sklearn.metrics import roc_auc_score

from ._common import canon, read_csv

FEATURES = ["mol_weight", "measured_flag", "batch_no"]


def solve(data_dir):
    rows = read_csv(Path(data_dir) / "p25_leak.csv")
    train = {}
    for r in rows:
        if r["split"] == "train":
            train.setdefault(canon(r["smiles"]), []).append(r["id"])
    pairs, leaked = [], set()
    for r in rows:
        if r["split"] == "test":
            for tid in train.get(canon(r["smiles"]), []):
                pairs.append([tid, r["id"]])
                leaked.add(r["id"])
    y = [int(r["label"]) for r in rows]
    leaky = []
    for col in FEATURES:
        auc = roc_auc_score(y, [float(r[col]) for r in rows])
        if auc >= 0.95 or auc <= 0.05:
            leaky.append(col)
    return {"duplicate_pairs": sorted(pairs), "n_test_rows_leaked": len(leaked),
            "leaky_columns": sorted(leaky)}
