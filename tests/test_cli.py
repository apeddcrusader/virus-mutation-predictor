"""Tests for mutation_scorer CLI."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

DEMO_CSV = Path(__file__).parent.parent / "demo_data" / "mutations.csv"


def _run_cli(*args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, "-m", "mutation_scorer", *args],
        capture_output=True,
        text=True,
    )


class TestCLI:
    def test_cli_help(self):
        result = _run_cli("--help")
        assert result.returncode == 0
        assert "virus-mutation-predictor" in result.stdout.lower()

    def test_cli_score_demo(self):
        result = _run_cli("score", "--mutation", "HA:K145N", "--region", "antigenic_site")
        assert result.returncode == 0
        assert "HA:K145N" in result.stdout
        assert "Interpretation" in result.stdout

    def test_cli_score_json(self):
        result = _run_cli(
            "score",
            "--mutation",
            "HA:K145N",
            "--region",
            "antigenic_site",
            "--format",
            "json",
        )
        assert result.returncode == 0
        data = json.loads(result.stdout)
        assert data["mutation_str"] == "HA:K145N"
        assert "overall_score" in data

    def test_cli_batch_csv(self):
        result = _run_cli("batch", "--input", str(DEMO_CSV), "--format", "json")
        assert result.returncode == 0
        data = json.loads(result.stdout)
        assert data["mutations_scored"] == 10
        assert len(data["scores"]) == 10

    def test_cli_batch_text(self):
        result = _run_cli("batch", "--input", str(DEMO_CSV))
        assert result.returncode == 0
        assert "HA:K145N" in result.stdout
        assert "NA:R292K" in result.stdout

    def test_cli_score_output_file(self, tmp_path: Path):
        out = tmp_path / "result.json"
        result = _run_cli(
            "score",
            "--mutation",
            "K145N",
            "--format",
            "json",
            "--output",
            str(out),
        )
        assert result.returncode == 0
        assert out.exists()
        data = json.loads(out.read_text(encoding="utf-8"))
        assert data["mutation_str"] == "K145N"

    def test_cli_no_command_shows_help(self):
        result = _run_cli()
        assert result.returncode == 0
        assert "virus-mutation-predictor" in result.stdout.lower()
