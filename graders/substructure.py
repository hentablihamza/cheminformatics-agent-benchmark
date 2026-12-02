"""Grader for the "substructure" family."""
from functools import partial

from .base import grade_task

ALLOWED_MODES = {"number", "id_set", "dict_set", "table_number", "dict_number"}

grade = partial(grade_task, allowed_modes=ALLOWED_MODES)
