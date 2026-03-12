"""virus-mutation-predictor core logic."""

from __future__ import annotations

import re

from mutation_scorer.schemas import BatchResult, Mutation, MutationScore, PropertyChange

# ---------------------------------------------------------------------------
# Standard amino acid 1-letter codes
# ---------------------------------------------------------------------------
AMINO_ACIDS = list("ARNDCEQGHILKMFPSTWYV")

# ---------------------------------------------------------------------------
# BLOSUM62 substitution matrix (symmetric, standard 20x20).
# Rows/cols ordered: A R N D C E Q G H I L K M F P S T W Y V
# Values taken from the NCBI BLOSUM62 reference.
# ---------------------------------------------------------------------------
_BLOSUM62_ROWS = [
    #  A   R   N   D   C   E   Q   G   H   I   L   K   M   F   P   S   T   W   Y   V
    [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],  # A
    [-1, 5, 0, -2, -3, 0, 1, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],  # R
    [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],  # N
    [-2, -2, 1, 6, -3, 2, 0, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],  # D
    [0, -3, -3, -3, 9, -4, -3, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],  # C
    [-1, 0, 0, 2, -4, 5, 2, -2, 0, -3, -3, 1, 0, -3, -1, 0, -1, -3, -2, -2],  # E
    [-1, 1, 0, 0, -3, 2, 5, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],  # Q
    [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],  # G
    [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],  # H
    [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],  # I
    [-1, -2, -3, -4, -1, -3, -2, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],  # L
    [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],  # K
    [-1, -1, -2, -3, -1, 0, 0, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],  # M
    [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],  # F
    [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],  # P
    [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],  # S
    [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],  # T
    [-3, -3, -4, -4, -2, -3, -2, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],  # W
    [-2, -2, -2, -3, -2, -2, -1, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],  # Y
    [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],  # V
]

BLOSUM62: dict[tuple[str, str], int] = {}
for _i, _aa1 in enumerate(AMINO_ACIDS):
    for _j, _aa2 in enumerate(AMINO_ACIDS):
        BLOSUM62[(_aa1, _aa2)] = _BLOSUM62_ROWS[_i][_j]

# ---------------------------------------------------------------------------
# Amino acid physicochemical properties
# ---------------------------------------------------------------------------
AA_PROPERTIES: dict[str, dict[str, float | str]] = {
    "A": {"charge": 0.0, "hydrophobicity": 1.8, "molecular_weight": 89.1, "size": "small"},
    "R": {"charge": 1.0, "hydrophobicity": -4.5, "molecular_weight": 174.2, "size": "large"},
    "N": {"charge": 0.0, "hydrophobicity": -3.5, "molecular_weight": 132.1, "size": "medium"},
    "D": {"charge": -1.0, "hydrophobicity": -3.5, "molecular_weight": 133.1, "size": "medium"},
    "C": {"charge": 0.0, "hydrophobicity": 2.5, "molecular_weight": 121.2, "size": "small"},
    "E": {"charge": -1.0, "hydrophobicity": -3.5, "molecular_weight": 147.1, "size": "medium"},
    "Q": {"charge": 0.0, "hydrophobicity": -3.5, "molecular_weight": 146.2, "size": "medium"},
    "G": {"charge": 0.0, "hydrophobicity": -0.4, "molecular_weight": 75.0, "size": "small"},
    "H": {"charge": 0.5, "hydrophobicity": -3.2, "molecular_weight": 155.2, "size": "medium"},
    "I": {"charge": 0.0, "hydrophobicity": 4.5, "molecular_weight": 131.2, "size": "medium"},
    "L": {"charge": 0.0, "hydrophobicity": 3.8, "molecular_weight": 131.2, "size": "medium"},
    "K": {"charge": 1.0, "hydrophobicity": -3.9, "molecular_weight": 146.2, "size": "medium"},
    "M": {"charge": 0.0, "hydrophobicity": 1.9, "molecular_weight": 149.2, "size": "medium"},
    "F": {"charge": 0.0, "hydrophobicity": 2.8, "molecular_weight": 165.2, "size": "large"},
    "P": {"charge": 0.0, "hydrophobicity": -1.6, "molecular_weight": 115.1, "size": "small"},
    "S": {"charge": 0.0, "hydrophobicity": -0.8, "molecular_weight": 105.1, "size": "small"},
    "T": {"charge": 0.0, "hydrophobicity": -0.7, "molecular_weight": 119.1, "size": "small"},
    "W": {"charge": 0.0, "hydrophobicity": -0.9, "molecular_weight": 204.2, "size": "large"},
    "Y": {"charge": 0.0, "hydrophobicity": -1.3, "molecular_weight": 181.2, "size": "large"},
    "V": {"charge": 0.0, "hydrophobicity": 4.2, "molecular_weight": 117.1, "size": "medium"},
}

# ---------------------------------------------------------------------------
# Region annotation weights
# ---------------------------------------------------------------------------
REGION_WEIGHTS: dict[str, float] = {
    "active_site": 2.0,
    "binding_site": 1.8,
    "antigenic_site": 1.5,
    "transmembrane": 1.2,
    "surface": 1.3,
    "buried": 0.8,
    "linker": 0.5,
    "unknown": 1.0,
}

# ---------------------------------------------------------------------------
# Mutation string regex: "PROTEIN:REFposALT" or "REFposALT"
# ---------------------------------------------------------------------------
_MUTATION_RE = re.compile(r"^(?:([A-Za-z0-9_]+):)?([A-Z])(\d+)([A-Z])$")


def parse_mutation(mutation_str: str, region: str | None = None) -> Mutation:
    """Parse a mutation string like 'HA:K145N' or 'K145N'.

    Args:
        mutation_str: Mutation in ``PROTEIN:REFposALT`` or ``REFposALT`` format.
        region: Optional region annotation.

    Returns:
        A :class:`Mutation` dataclass instance.

    Raises:
        ValueError: If *mutation_str* cannot be parsed.
    """
    m = _MUTATION_RE.match(mutation_str.strip())
    if not m:
        raise ValueError(f"Cannot parse mutation string: '{mutation_str}'")
    protein = m.group(1) or ""
    ref_aa = m.group(2)
    position = int(m.group(3))
    alt_aa = m.group(4)
    return Mutation(
        protein=protein,
        position=position,
        ref_aa=ref_aa,
        alt_aa=alt_aa,
        region=region,
    )


def compute_blosum62_score(ref: str, alt: str) -> int:
    """Look up the BLOSUM62 substitution score for a pair of amino acids.

    Args:
        ref: Reference amino acid (1-letter code).
        alt: Alternate amino acid (1-letter code).

    Returns:
        Integer BLOSUM62 score.

    Raises:
        KeyError: If either amino acid is not in the standard 20.
    """
    ref = ref.upper()
    alt = alt.upper()
    try:
        return BLOSUM62[(ref, alt)]
    except KeyError:
        raise KeyError(
            f"Unknown amino acid pair: ({ref}, {alt}). Both must be standard 1-letter codes."
        ) from None


def compute_radicality(ref: str, alt: str) -> float:
    """Compute a radicality score in ``[0.0, 1.0]`` based on property diffs.

    The score is the weighted average of normalised differences in:
      - charge   (weight 0.40, max delta 2.0)
      - hydrophobicity (weight 0.35, max delta 9.0 on Kyte-Doolittle scale)
      - size category change (weight 0.25, 0.0 same / 0.5 adjacent / 1.0 extreme)

    Args:
        ref: Reference amino acid.
        alt: Alternate amino acid.

    Returns:
        Float radicality in ``[0.0, 1.0]``.
    """
    ref = ref.upper()
    alt = alt.upper()
    p_ref = AA_PROPERTIES[ref]
    p_alt = AA_PROPERTIES[alt]

    # Charge component (max possible delta = 2.0, e.g. K(+1) -> D(-1))
    charge_delta = abs(float(p_ref["charge"]) - float(p_alt["charge"]))
    charge_norm = min(charge_delta / 2.0, 1.0)

    # Hydrophobicity component (Kyte-Doolittle range: -4.5 to 4.5, max delta 9.0)
    hydro_delta = abs(float(p_ref["hydrophobicity"]) - float(p_alt["hydrophobicity"]))
    hydro_norm = min(hydro_delta / 9.0, 1.0)

    # Size component
    size_order = {"small": 0, "medium": 1, "large": 2}
    size_diff = abs(size_order[str(p_ref["size"])] - size_order[str(p_alt["size"])])
    if size_diff == 0:
        size_norm = 0.0
    elif size_diff == 1:
        size_norm = 0.5
    else:
        size_norm = 1.0

    return 0.40 * charge_norm + 0.35 * hydro_norm + 0.25 * size_norm


def compute_property_changes(ref: str, alt: str) -> list[PropertyChange]:
    """Compute a list of property changes between two amino acids.

    Args:
        ref: Reference amino acid.
        alt: Alternate amino acid.

    Returns:
        List of :class:`PropertyChange` for charge, hydrophobicity, and
        molecular weight.
    """
    ref = ref.upper()
    alt = alt.upper()
    p_ref = AA_PROPERTIES[ref]
    p_alt = AA_PROPERTIES[alt]
    changes: list[PropertyChange] = []
    for prop in ("charge", "hydrophobicity", "molecular_weight"):
        rv = float(p_ref[prop])
        av = float(p_alt[prop])
        changes.append(
            PropertyChange(
                property_name=prop,
                ref_value=rv,
                alt_value=av,
                delta=round(av - rv, 4),
            )
        )
    return changes


def _interpret(overall: float) -> str:
    """Return a human-readable interpretation of the overall score."""
    if overall < 0.15:
        return "conservative"
    if overall < 0.40:
        return "moderate"
    if overall < 0.70:
        return "radical"
    return "highly disruptive"


def _normalise_blosum(score: int) -> float:
    """Normalise a BLOSUM62 score to roughly ``[0, 1]``.

    Identity scores (diag) range from 4 (A) to 11 (W); off-diag min is -4.
    We map the range ``[-4, 11]`` -> ``[0, 1]`` then clamp.
    A *high* normalised value means *favourable* substitution (low radicality).
    """
    lo, hi = -4.0, 11.0
    return max(0.0, min(1.0, (score - lo) / (hi - lo)))


def score_mutation(mutation: Mutation) -> MutationScore:
    """Score a single mutation combining BLOSUM62, radicality, and region.

    ``overall = radicality * region_weight * (1 - normalised_blosum)``

    Args:
        mutation: A :class:`Mutation` instance.

    Returns:
        A :class:`MutationScore` with all computed fields.
    """
    blosum = compute_blosum62_score(mutation.ref_aa, mutation.alt_aa)
    radicality = compute_radicality(mutation.ref_aa, mutation.alt_aa)
    region_key = (mutation.region or "unknown").lower()
    region_weight = REGION_WEIGHTS.get(region_key, REGION_WEIGHTS["unknown"])

    norm_blosum = _normalise_blosum(blosum)
    overall = radicality * region_weight * (1.0 - norm_blosum)
    overall = round(overall, 4)

    prop_changes = compute_property_changes(mutation.ref_aa, mutation.alt_aa)
    interpretation = _interpret(overall)

    # Build canonical mutation string
    prefix = f"{mutation.protein}:" if mutation.protein else ""
    mut_str = f"{prefix}{mutation.ref_aa}{mutation.position}{mutation.alt_aa}"

    return MutationScore(
        mutation_str=mut_str,
        blosum62_score=blosum,
        radicality=round(radicality, 4),
        region_weight=region_weight,
        overall_score=overall,
        property_changes=prop_changes,
        interpretation=interpretation,
    )


def score_batch(mutations: list[Mutation]) -> BatchResult:
    """Score a list of mutations.

    Args:
        mutations: List of :class:`Mutation` instances.

    Returns:
        A :class:`BatchResult` containing all scored mutations.
    """
    scores = [score_mutation(m) for m in mutations]
    return BatchResult(mutations_scored=len(scores), scores=scores)
