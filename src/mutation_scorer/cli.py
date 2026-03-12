"""virus-mutation-predictor CLI."""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import asdict
from pathlib import Path

from mutation_scorer.core import parse_mutation, score_batch, score_mutation
from mutation_scorer.utils import load_mutations_csv, write_json

# -------------------------------------------------------------------
# Formatters
# -------------------------------------------------------------------


def _format_score_text(score: object) -> str:
    """Format a single MutationScore as human-readable text."""
    d = asdict(score) if hasattr(score, "__dataclass_fields__") else score  # type: ignore[arg-type]
    lines = [
        f"Mutation:        {d['mutation_str']}",
        f"BLOSUM62:        {d['blosum62_score']}",
        f"Radicality:      {d['radicality']:.4f}",
        f"Region weight:   {d['region_weight']:.1f}",
        f"Overall score:   {d['overall_score']:.4f}",
        f"Interpretation:  {d['interpretation']}",
    ]
    if d.get("property_changes"):
        lines.append("Property changes:")
        for pc in d["property_changes"]:
            if isinstance(pc, dict):
                name, delta = pc["property_name"], pc["delta"]
            else:
                name, delta = pc.property_name, pc.delta
            lines.append(f"  {name}: {delta:+.4f}")
    return "\n".join(lines)


def _output(data: object, fmt: str, output_path: str | None) -> None:
    """Emit *data* in the requested format to stdout or a file."""
    if fmt == "json":
        text = json.dumps(
            asdict(data) if hasattr(data, "__dataclass_fields__") else data,  # type: ignore[arg-type]
            indent=2,
        )
    else:
        # text format
        if hasattr(data, "scores"):
            parts = []
            for s in data.scores:  # type: ignore[union-attr]
                parts.append(_format_score_text(s))
            text = ("\n" + "-" * 40 + "\n").join(parts)
        else:
            text = _format_score_text(data)

    if output_path:
        path = Path(output_path)
        if fmt == "json":
            write_json(
                asdict(data) if hasattr(data, "__dataclass_fields__") else data,  # type: ignore[arg-type]
                path,
            )
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text + "\n", encoding="utf-8")
        print(f"Output written to {path}")
    else:
        print(text)


# -------------------------------------------------------------------
# CLI entry point
# -------------------------------------------------------------------


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="virus-mutation-predictor",
        description=(
            "Lightweight mutation effect scorer using amino acid properties and region annotations"
        ),
    )
    parser.add_argument("--version", action="version", version="0.1.0")
    sub = parser.add_subparsers(dest="command")

    # -- score subcommand --
    p_score = sub.add_parser("score", help="Score a single mutation")
    p_score.add_argument(
        "--mutation",
        "-m",
        required=True,
        help="Mutation string, e.g. 'HA:K145N' or 'K145N'",
    )
    p_score.add_argument(
        "--region",
        "-r",
        default=None,
        help="Region annotation (e.g. 'antigenic_site')",
    )
    p_score.add_argument(
        "--format",
        "-f",
        choices=["json", "text"],
        default="text",
        dest="fmt",
    )
    p_score.add_argument("--output", "-o", default=None)

    # -- batch subcommand --
    p_batch = sub.add_parser("batch", help="Score mutations from a file")
    p_batch.add_argument(
        "--input",
        "-i",
        required=True,
        help="Path to CSV or JSON file with mutations",
    )
    p_batch.add_argument(
        "--format",
        "-f",
        choices=["json", "text"],
        default="text",
        dest="fmt",
    )
    p_batch.add_argument("--output", "-o", default=None)

    args = parser.parse_args(argv)

    if args.command is None:
        parser.print_help()
        sys.exit(0)

    if args.command == "score":
        mutation = parse_mutation(args.mutation, region=args.region)
        result = score_mutation(mutation)
        _output(result, args.fmt, args.output)

    elif args.command == "batch":
        input_path = Path(args.input)
        if input_path.suffix.lower() == ".csv":
            mutations = load_mutations_csv(input_path)
        elif input_path.suffix.lower() == ".json":
            import json as _json

            raw = _json.loads(input_path.read_text(encoding="utf-8"))
            mutations = [
                parse_mutation(
                    item.get("mutation", ""),
                    region=item.get("region"),
                )
                for item in raw
            ]
        else:
            print(f"Unsupported file format: {input_path.suffix}", file=sys.stderr)
            sys.exit(1)

        result = score_batch(mutations)
        _output(result, args.fmt, args.output)


if __name__ == "__main__":
    main()
