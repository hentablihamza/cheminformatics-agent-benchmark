"""Gold for p24: how much a random split inflates AUC compared with the scaffold split.

Same model/features as p22. Random split: sklearn train_test_split(test_size=0.2, random_state=0).
"""
import numpy as np
from sklearn.model_selection import train_test_split

from .p21_scaffold_split import scaffold_split
from .p22_scaffold_auc import fit_auc, load


def solve(data_dir):
    rows, mols, X, y = load(data_dir)
    s_train, s_test = scaffold_split(rows, mols)
    r_train, r_test = train_test_split(np.arange(len(rows)), test_size=0.2, random_state=0)
    auc_scaf = fit_auc(X, y, s_train, s_test)
    auc_rand = fit_auc(X, y, r_train, r_test)
    return {"auc_random": round(auc_rand, 4), "auc_scaffold": round(auc_scaf, 4),
            "inflation": round(auc_rand - auc_scaf, 4)}
