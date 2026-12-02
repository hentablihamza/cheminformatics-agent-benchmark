"""Grader for the "modelling" family."""
from functools import partial

from .base import grade_task

ALLOWED_MODES = {"number", "id_set", "exact", "dict_number", "pair_set"}

grade = partial(grade_task, allowed_modes=ALLOWED_MODES)
