"""Lightweight mutation effect scorer using amino acid properties and region annotations."""

from __future__ import annotations

__version__ = "0.1.0"

from mutation_scorer.core import (
    AA_PROPERTIES,
    BLOSUM62,
    REGION_WEIGHTS,
    compute_blosum62_score,
    compute_property_changes,
    compute_radicality,
    parse_mutation,
    score_batch,
    score_mutation,
)
from mutation_scorer.schemas import BatchResult, Mutation, MutationScore, PropertyChange

__all__ = [
    "AA_PROPERTIES",
    "BLOSUM62",
    "BatchResult",
    "Mutation",
    "MutationScore",
    "PropertyChange",
    "REGION_WEIGHTS",
    "compute_blosum62_score",
    "compute_property_changes",
    "compute_radicality",
    "parse_mutation",
    "score_batch",
    "score_mutation",
]
