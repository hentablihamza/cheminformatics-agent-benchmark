"""Grader for the "similarity" family."""
from functools import partial

from .base import grade_task

ALLOWED_MODES = {"number", "id_set", "ordered_list", "dict_number", "dict_set", "pair_set", "exact", "dict_exact"}

grade = partial(grade_task, allowed_modes=ALLOWED_MODES)
