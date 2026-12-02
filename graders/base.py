"""Shared grading interface.

Every family grader exposes ``grade(task, answer, gold) -> dict`` where

* ``task``   is the parsed task YAML (its ``scoring`` list drives grading),
* ``answer`` is the JSON object the agent wrote (any shape; never trusted),
* ``gold``   is the committed gold JSON object.

The result is ``{"score": float, "passed": bool, "fields": {key: {...}}}``.
Task score = mean of field scores. A task *passes* only if every field passes.
Graders are pure code: no network, no randomness, no LLM judge.

Field modes (set per field in the task's ``scoring`` list)
----------------------------------------------------------
number        |a-b| <= tol_abs + tol_rel*|b|
exact         JSON equality (strings, ints, booleans, plain lists)
smiles        canonical-SMILES equality (RDKit, isomeric)
smiles_set    list of SMILES compared as a set of canonical SMILES
id_set        set of ids; ``metric: exact`` or ``metric: jaccard`` + ``min_jaccard``
ordered_list  list equal element-wise and in order
dict_number   {key: number}; ``tol_abs``/``tol_rel`` as for number; score = fraction of keys right
dict_exact    {key: value}; JSON equality per key; score = fraction of keys right
dict_smiles   {key: smiles}; canonical-SMILES equality; score = fraction of keys right
dict_set      {key: [ids]}; exact set equality per key; score = fraction of keys right
table_number  {row: {col: number}}; ``tol`` maps col -> abs tolerance (default 0)
pair_set      list of 2-element lists, compared as a set of unordered pairs
"""
from __future__ import annotations

from numbers import Real

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def _num(x):
    return isinstance(x, Real) and not isinstance(x, bool)


def _canon(s):
    if not isinstance(s, str):
        return None
    m = Chem.MolFromSmiles(s)
    return None if m is None else Chem.MolToSmiles(m)


def _close(a, b, tol_abs=0.0, tol_rel=0.0):
    return _num(a) and _num(b) and abs(a - b) <= tol_abs + tol_rel * abs(b)


def _field(spec, a, g):
    mode = spec["mode"]
    if mode == "number":
        ok = _close(a, g, spec.get("tol_abs", 0.0), spec.get("tol_rel", 0.0))
        return float(ok), ok, {}
    if mode == "exact":
        ok = a == g
        return float(ok), ok, {}
    if mode == "smiles":
        ca = _canon(a)
        ok = ca is not None and ca == _canon(g)
        return float(ok), ok, {}
    if mode == "ordered_list":
        ok = isinstance(a, list) and a == g
        return float(ok), ok, {}
    if mode == "id_set":
        if not isinstance(a, list):
            return 0.0, False, {}
        sa, sg = set(map(str, a)), set(map(str, g))
        union = sa | sg
        jac = 1.0 if not union else len(sa & sg) / len(union)
        if spec.get("metric", "exact") == "jaccard":
            ok = jac >= spec["min_jaccard"]
            return jac, ok, {"jaccard": round(jac, 4)}
        ok = sa == sg
        return float(ok), ok, {"jaccard": round(jac, 4)}
    if mode == "smiles_set":
        if not isinstance(a, list):
            return 0.0, False, {}
        ca = {_canon(x) for x in a}
        cg = {_canon(x) for x in g}
        ok = None not in ca and ca == cg
        union = ca | cg
        return float(ok), ok, {"jaccard": round(len(ca & cg) / len(union), 4) if union else 1.0}
    if mode == "pair_set":
        def norm(ps):
            return {tuple(sorted(map(str, p))) for p in ps}
        try:
            sa, sg = norm(a), norm(g)
        except TypeError:
            return 0.0, False, {}
        ok = sa == sg
        union = sa | sg
        return float(ok), ok, {"jaccard": round(len(sa & sg) / len(union), 4) if union else 1.0}
    if mode == "dict_exact":
        if not isinstance(a, dict):
            return 0.0, False, {}
        good = sum(a.get(k) == v for k, v in g.items())
        return (good / len(g) if g else 1.0), good == len(g), {"correct": f"{good}/{len(g)}"}
    if mode in ("dict_number", "dict_smiles", "dict_set"):
        if not isinstance(a, dict):
            return 0.0, False, {}
        good = 0
        for k, gv in g.items():
            av = a.get(k)
            if mode == "dict_number":
                good += _close(av, gv, spec.get("tol_abs", 0.0), spec.get("tol_rel", 0.0))
            elif mode == "dict_smiles":
                ca = _canon(av)
                good += ca is not None and ca == _canon(gv)
            else:
                good += isinstance(av, list) and set(map(str, av)) == set(map(str, gv))
        frac = good / len(g) if g else 1.0
        return frac, good == len(g), {"correct": f"{good}/{len(g)}"}
    if mode == "table_number":
        if not isinstance(a, dict):
            return 0.0, False, {}
        tol = spec.get("tol", {})
        good = total = 0
        for row, cols in g.items():
            for col, gv in cols.items():
                total += 1
                av = a.get(row, {}).get(col) if isinstance(a.get(row), dict) else None
                good += _close(av, gv, tol.get(col, 0.0))
        frac = good / total if total else 1.0
        return frac, good == total, {"correct": f"{good}/{total}"}
    raise ValueError(f"unknown scoring mode: {mode}")


def grade_task(task, answer, gold, allowed_modes=None):
    fields, scores = {}, []
    if not isinstance(answer, dict):
        answer = {}
    for spec in task["scoring"]:
        if allowed_modes is not None and spec["mode"] not in allowed_modes:
            raise ValueError(f"{task['id']}: mode {spec['mode']} not allowed for family {task['family']}")
        key = spec["key"]
        if key not in answer:
            score, ok, info = 0.0, False, {"error": "missing key"}
        else:
            try:
                score, ok, info = _field(spec, answer[key], gold[key])
            except Exception as exc:  # malformed answers score 0, they never crash the grader
                score, ok, info = 0.0, False, {"error": f"malformed: {type(exc).__name__}"}
        fields[key] = {"score": round(score, 4), "passed": bool(ok), **info}
        scores.append(score)
    mean = sum(scores) / len(scores) if scores else 0.0
    return {"score": round(mean, 4), "passed": all(f["passed"] for f in fields.values()), "fields": fields}
