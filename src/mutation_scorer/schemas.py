"""virus-mutation-predictor data schemas."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass(frozen=True)
class Mutation:
    """A single amino acid mutation."""

    protein: str
    position: int
    ref_aa: str
    alt_aa: str
    region: str | None = None


@dataclass(frozen=True)
class PropertyChange:
    """Change in a physicochemical property between reference and alternate AA."""

    property_name: str
    ref_value: float
    alt_value: float
    delta: float


@dataclass(frozen=True)
class MutationScore:
    """Scored mutation with interpretation."""

    mutation_str: str
    blosum62_score: int
    radicality: float
    region_weight: float
    overall_score: float
    property_changes: list[PropertyChange] = field(default_factory=list)
    interpretation: str = ""


@dataclass(frozen=True)
class BatchResult:
    """Result of scoring a batch of mutations."""

    mutations_scored: int
    scores: list[MutationScore] = field(default_factory=list)
