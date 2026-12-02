"""Gold for p22: ROC-AUC of a fixed random forest on the scaffold-split test set.

Features: Morgan r=2, 2048-bit vectors. Model: RandomForestClassifier(n_estimators=200,
random_state=0, n_jobs=1). Split: the p21 scaffold split.
"""
from pathlib import Path

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score

from ._common import fp_array, load_mols
from .p21_scaffold_split import scaffold_split


def fit_auc(X, y, train, test):
    clf = RandomForestClassifier(n_estimators=200, random_state=0, n_jobs=1)
    clf.fit(X[train], y[train])
    return float(roc_auc_score(y[test], clf.predict_proba(X[test])[:, 1]))


def load(data_dir):
    rows, mols = load_mols(Path(data_dir) / "ml_set.csv")
    X = np.array([fp_array(m) for m in mols])
    y = np.array([int(r["label"]) for r in rows])
    return rows, mols, X, y


def solve(data_dir):
    rows, mols, X, y = load(data_dir)
    train, test = scaffold_split(rows, mols)
    return {"n_train": len(train), "n_test": len(test), "test_auc": round(fit_auc(X, y, train, test), 4)}
