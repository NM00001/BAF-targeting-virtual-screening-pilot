#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import logging
import sys
from pathlib import Path


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("plot_scores")
    logger.handlers.clear()
    logger.propagate = False
    logger.setLevel(logging.DEBUG)

    handler = logging.StreamHandler()
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(handler)
    return logger


def _resolve(project_root: Path, p: Path) -> Path:
    return p.resolve() if p.is_absolute() else (project_root / p).resolve()


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Plot a histogram of docking scores.")
    parser.add_argument("--results", type=Path, required=True, help="Path to results.csv.")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("score_distribution.png"),
        help="Output PNG path (default: score_distribution.png).",
    )
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]
    results_path = _resolve(project_root, args.results)
    out_path = _resolve(project_root, args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    if not results_path.exists():
        logger.error("Results file not found: %s", results_path)
        return 2

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # type: ignore
    except Exception:
        logger.error("matplotlib is not available; skipping plot generation.")
        return 2

    scores: list[float] = []
    with results_path.open() as f:
        reader = csv.DictReader(f)
        for r in reader:
            s = (r.get("score_kcal_mol") or "").strip()
            if not s:
                continue
            try:
                scores.append(float(s))
            except Exception:
                continue

    if not scores:
        logger.error("No scores found in: %s", results_path)
        return 2

    plt.figure(figsize=(6, 4))
    plt.hist(scores, bins=30, edgecolor="black")
    plt.xlabel("Docking score (kcal/mol)")
    plt.ylabel("Count")
    plt.title("Score distribution")
    plt.tight_layout()
    plt.savefig(out_path, dpi=200)
    logger.info("Wrote: %s", out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

