"""virus-mutation-predictor utilities."""

from __future__ import annotations

import csv
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any

from mutation_scorer.core import parse_mutation
from mutation_scorer.schemas import Mutation


def load_mutations_csv(path: Path) -> list[Mutation]:
    """Load mutations from a CSV file.

    Expected columns: ``mutation`` (required), ``region`` (optional).

    Args:
        path: Path to the CSV file.

    Returns:
        List of :class:`Mutation` instances.

    Raises:
        FileNotFoundError: If *path* does not exist.
        ValueError: If a row cannot be parsed.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"CSV file not found: {path}")

    mutations: list[Mutation] = []
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            mut_str = row.get("mutation", "").strip()
            if not mut_str:
                continue
            region = row.get("region", "").strip() or None
            mutations.append(parse_mutation(mut_str, region=region))
    return mutations


def write_json(data: Any, path: Path) -> None:
    """Write data to a JSON file, converting dataclasses as needed.

    Args:
        data: Any JSON-serialisable object or dataclass instance.
        path: Destination file path (parent dirs created automatically).
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    def _default(obj: Any) -> Any:
        if hasattr(obj, "__dataclass_fields__"):
            return asdict(obj)
        raise TypeError(f"Object of type {type(obj).__name__} is not JSON serializable")

    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2, default=_default)
        fh.write("\n")
