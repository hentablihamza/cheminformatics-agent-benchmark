"""Helpers shared by the reference solutions. Every solution is ``solve(data_dir) -> dict``."""
import csv
from pathlib import Path

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")

# Fixed fingerprint definition used by every similarity / modelling task.
MORGAN_RADIUS = 2
MORGAN_BITS = 2048
_GEN = rdFingerprintGenerator.GetMorganGenerator(radius=MORGAN_RADIUS, fpSize=MORGAN_BITS)


def read_csv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def mol(smiles):
    m = Chem.MolFromSmiles(smiles)
    assert m is not None, smiles
    return m


def canon(smiles):
    return Chem.MolToSmiles(mol(smiles))


def rnd(x, n=4):
    return round(float(x), n)


def fp(m):
    """Morgan radius 2, 2048-bit bit vector (RDKit rdFingerprintGenerator)."""
    return _GEN.GetFingerprint(m)


def fp_array(m):
    return np.array(list(_GEN.GetFingerprint(m)), dtype=np.uint8)


def tanimoto(a, b):
    return DataStructs.TanimotoSimilarity(a, b)


def load_mols(path):
    rows = read_csv(path)
    return rows, [mol(r["smiles"]) for r in rows]
