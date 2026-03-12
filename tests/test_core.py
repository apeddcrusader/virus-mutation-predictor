"""Tests for mutation_scorer.core."""

from __future__ import annotations

import pytest

from mutation_scorer.core import (
    AA_PROPERTIES,
    AMINO_ACIDS,
    BLOSUM62,
    REGION_WEIGHTS,
    compute_blosum62_score,
    compute_property_changes,
    compute_radicality,
    parse_mutation,
    score_batch,
    score_mutation,
)
from mutation_scorer.schemas import Mutation

# -------------------------------------------------------------------
# parse_mutation
# -------------------------------------------------------------------


class TestParseMutation:
    def test_parse_mutation_full_format(self):
        """Parse 'HA:K145N' -> protein=HA, ref=K, pos=145, alt=N."""
        m = parse_mutation("HA:K145N")
        assert m.protein == "HA"
        assert m.ref_aa == "K"
        assert m.position == 145
        assert m.alt_aa == "N"

    def test_parse_mutation_short_format(self):
        """Parse 'K145N' -> protein='', ref=K, pos=145, alt=N."""
        m = parse_mutation("K145N")
        assert m.protein == ""
        assert m.ref_aa == "K"
        assert m.position == 145
        assert m.alt_aa == "N"

    def test_parse_mutation_with_region(self):
        m = parse_mutation("HA:D190E", region="binding_site")
        assert m.region == "binding_site"

    def test_parse_mutation_invalid(self):
        with pytest.raises(ValueError, match="Cannot parse"):
            parse_mutation("not-a-mutation")


# -------------------------------------------------------------------
# BLOSUM62
# -------------------------------------------------------------------


class TestBlosum62:
    def test_blosum62_lookup_known_pair(self):
        """K->N should be 0 in BLOSUM62."""
        assert compute_blosum62_score("K", "N") == 0

    def test_blosum62_identity(self):
        """Same AA substitution should always have a positive score."""
        for aa in AMINO_ACIDS:
            score = compute_blosum62_score(aa, aa)
            assert score > 0, f"Identity score for {aa} should be positive, got {score}"

    def test_blosum62_symmetry(self):
        """BLOSUM62 is symmetric: score(A,B) == score(B,A)."""
        for aa1 in AMINO_ACIDS:
            for aa2 in AMINO_ACIDS:
                assert BLOSUM62[(aa1, aa2)] == BLOSUM62[(aa2, aa1)], (
                    f"Asymmetry for ({aa1}, {aa2})"
                )

    def test_blosum62_unknown_raises(self):
        with pytest.raises(KeyError):
            compute_blosum62_score("X", "A")

    def test_blosum62_matrix_completeness(self):
        """All 20x20 pairs should be present."""
        assert len(BLOSUM62) == 400


# -------------------------------------------------------------------
# Radicality
# -------------------------------------------------------------------


class TestRadicality:
    def test_radicality_conservative(self):
        """D->E: same charge, similar size/hydro -- radicality should be low."""
        r = compute_radicality("D", "E")
        assert 0.0 <= r < 0.15, f"D->E radicality {r} should be < 0.15"

    def test_radicality_radical(self):
        """K->D: charge reversal (+1 to -1) -- radicality should be high."""
        r = compute_radicality("K", "D")
        assert r > 0.35, f"K->D radicality {r} should be > 0.35"

    def test_radicality_identity(self):
        """Same AA -> radicality should be 0.0."""
        for aa in ("A", "K", "W"):
            assert compute_radicality(aa, aa) == 0.0

    def test_radicality_range(self):
        """Radicality is always in [0.0, 1.0]."""
        for aa1 in AMINO_ACIDS:
            for aa2 in AMINO_ACIDS:
                r = compute_radicality(aa1, aa2)
                assert 0.0 <= r <= 1.0, f"Radicality({aa1},{aa2}) = {r} out of range"


# -------------------------------------------------------------------
# Property changes
# -------------------------------------------------------------------


class TestPropertyChanges:
    def test_property_changes_count(self):
        changes = compute_property_changes("K", "D")
        assert len(changes) == 3

    def test_property_changes_names(self):
        changes = compute_property_changes("A", "V")
        names = {c.property_name for c in changes}
        assert names == {"charge", "hydrophobicity", "molecular_weight"}

    def test_charge_change_k_to_d(self):
        changes = compute_property_changes("K", "D")
        charge = next(c for c in changes if c.property_name == "charge")
        assert charge.delta == -2.0  # +1 -> -1


# -------------------------------------------------------------------
# Region weights
# -------------------------------------------------------------------


class TestRegionWeights:
    def test_region_weight_active_site_high(self):
        assert REGION_WEIGHTS["active_site"] == 2.0

    def test_region_weight_linker_low(self):
        assert REGION_WEIGHTS["linker"] == 0.5

    def test_region_weight_unknown_neutral(self):
        assert REGION_WEIGHTS["unknown"] == 1.0


# -------------------------------------------------------------------
# score_mutation
# -------------------------------------------------------------------


class TestScoreMutation:
    def test_score_mutation_overall_range(self):
        """Overall score should be non-negative."""
        m = Mutation(protein="HA", position=145, ref_aa="K", alt_aa="N", region="antigenic_site")
        result = score_mutation(m)
        assert result.overall_score >= 0.0

    def test_interpretation_strings(self):
        """Interpretation must be one of the four categories."""
        valid = {"conservative", "moderate", "radical", "highly disruptive"}
        # D->E in unknown region = conservative
        m1 = Mutation(protein="", position=1, ref_aa="D", alt_aa="E", region="unknown")
        assert score_mutation(m1).interpretation in valid

        # K->D in active_site = radical or highly disruptive
        m2 = Mutation(protein="", position=1, ref_aa="K", alt_aa="D", region="active_site")
        s2 = score_mutation(m2)
        assert s2.interpretation in valid
        assert s2.interpretation in ("radical", "highly disruptive")

    def test_mutation_str_format(self):
        m = Mutation(protein="HA", position=145, ref_aa="K", alt_aa="N")
        result = score_mutation(m)
        assert result.mutation_str == "HA:K145N"

    def test_mutation_str_no_protein(self):
        m = Mutation(protein="", position=145, ref_aa="K", alt_aa="N")
        result = score_mutation(m)
        assert result.mutation_str == "K145N"


# -------------------------------------------------------------------
# score_batch
# -------------------------------------------------------------------


class TestBatchScoring:
    def test_batch_scoring(self):
        mutations = [
            Mutation(protein="HA", position=145, ref_aa="K", alt_aa="N", region="antigenic_site"),
            Mutation(protein="NA", position=292, ref_aa="R", alt_aa="K", region="active_site"),
        ]
        result = score_batch(mutations)
        assert result.mutations_scored == 2
        assert len(result.scores) == 2
        for s in result.scores:
            assert s.overall_score >= 0.0

    def test_batch_empty(self):
        result = score_batch([])
        assert result.mutations_scored == 0
        assert result.scores == []


# -------------------------------------------------------------------
# Full pipeline
# -------------------------------------------------------------------


class TestFullPipeline:
    def test_full_pipeline(self):
        """End-to-end: parse -> score -> check fields."""
        mut = parse_mutation("HA:K145N", region="antigenic_site")
        result = score_mutation(mut)
        assert result.mutation_str == "HA:K145N"
        assert isinstance(result.blosum62_score, int)
        assert 0.0 <= result.radicality <= 1.0
        assert result.region_weight == 1.5
        assert result.overall_score >= 0.0
        assert result.interpretation in (
            "conservative",
            "moderate",
            "radical",
            "highly disruptive",
        )
        assert len(result.property_changes) == 3


# -------------------------------------------------------------------
# AA_PROPERTIES completeness
# -------------------------------------------------------------------


class TestAAProperties:
    def test_all_amino_acids_have_properties(self):
        for aa in AMINO_ACIDS:
            assert aa in AA_PROPERTIES, f"Missing properties for {aa}"
            props = AA_PROPERTIES[aa]
            assert "charge" in props
            assert "hydrophobicity" in props
            assert "molecular_weight" in props
            assert "size" in props
