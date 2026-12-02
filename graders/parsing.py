"""Grader for the "parsing" family."""
from functools import partial

from .base import grade_task

ALLOWED_MODES = {"number", "exact", "smiles", "smiles_set", "id_set", "dict_smiles", "ordered_list"}

grade = partial(grade_task, allowed_modes=ALLOWED_MODES)
