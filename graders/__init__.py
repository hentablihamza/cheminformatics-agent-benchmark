"""Per-family graders. ``grade_for(task)`` returns the scoring function of a task's family."""
from . import descriptors, modelling, parsing, similarity, substructure

FAMILIES = {
    "parsing": parsing.grade,
    "descriptors": descriptors.grade,
    "substructure": substructure.grade,
    "similarity": similarity.grade,
    "modelling": modelling.grade,
}


def grade_for(task):
    return FAMILIES[task["family"]]
