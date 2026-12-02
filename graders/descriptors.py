"""Grader for the "descriptors" family."""
from functools import partial

from .base import grade_task

ALLOWED_MODES = {"number", "exact", "smiles", "id_set", "ordered_list", "dict_number", "dict_set", "table_number"}

grade = partial(grade_task, allowed_modes=ALLOWED_MODES)
