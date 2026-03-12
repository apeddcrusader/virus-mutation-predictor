"""Smoke tests for mutation_scorer."""

from __future__ import annotations

from pathlib import Path

from mutation_scorer.core import score_batch
from mutation_scorer.utils import load_mutations_csv, write_json


def test_import():
    import mutation_scorer

    assert hasattr(mutation_scorer, "__version__")


def test_load_demo_csv(demo_data_dir: Path):
    csv_path = demo_data_dir / "mutations.csv"
    assert csv_path.exists(), f"Demo CSV not found at {csv_path}"
    mutations = load_mutations_csv(csv_path)
    assert len(mutations) == 10


def test_demo_csv_round_trip(demo_data_dir: Path, tmp_path: Path):
    """Load demo CSV, score all, write JSON, and read back."""
    mutations = load_mutations_csv(demo_data_dir / "mutations.csv")
    result = score_batch(mutations)
    out_path = tmp_path / "result.json"
    write_json(result, out_path)
    assert out_path.exists()

    import json

    data = json.loads(out_path.read_text(encoding="utf-8"))
    assert data["mutations_scored"] == 10
