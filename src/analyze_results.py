#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import logging
import math
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ResultRow:
    ligand_id: str
    score: float
    rank: int
    pose_path: str
    log_path: str


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("analyze_results")
    logger.handlers.clear()
    logger.propagate = False
    logger.setLevel(logging.DEBUG)

    handler = logging.StreamHandler()
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(handler)
    return logger


def _read_results(path: Path) -> list[ResultRow]:
    rows: list[ResultRow] = []
    with path.open() as f:
        reader = csv.DictReader(f)
        for r in reader:
            ligand_id = (r.get("ligand_id") or "").strip()
            score_s = (r.get("score_kcal_mol") or "").strip()
            rank_s = (r.get("rank") or "").strip()
            pose_path = (r.get("pose_path") or "").strip()
            log_path = (r.get("log_path") or "").strip()
            if not ligand_id or not score_s:
                continue
            rows.append(
                ResultRow(
                    ligand_id=ligand_id,
                    score=float(score_s),
                    rank=int(rank_s) if rank_s else 0,
                    pose_path=pose_path,
                    log_path=log_path,
                )
            )
    return rows


def _read_chembl_metadata(path: Path) -> dict[str, dict[str, str]]:
    meta: dict[str, dict[str, str]] = {}
    with path.open() as f:
        reader = csv.DictReader(f)
        for r in reader:
            chembl_id = (r.get("chembl_id") or "").strip()
            if not chembl_id:
                continue
            meta[chembl_id] = {k: (v or "").strip() for k, v in r.items()}
    return meta


def _write_top_hits(
    results: list[ResultRow],
    meta: dict[str, dict[str, str]],
    *,
    out_path: Path,
    top_n: int,
) -> list[dict[str, str]]:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    results_sorted = sorted(results, key=lambda r: r.score)[:top_n]
    rows: list[dict[str, str]] = []
    fieldnames = ["chembl_id", "score_kcal_mol", "rank", "mw", "logp", "smiles", "pose_path", "log_path"]
    with out_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in results_sorted:
            m = meta.get(r.ligand_id, {})
            row = {
                "chembl_id": r.ligand_id,
                "score_kcal_mol": f"{r.score:.3f}",
                "rank": str(r.rank),
                "mw": m.get("mw", ""),
                "logp": m.get("logp", ""),
                "smiles": m.get("smiles", ""),
                "pose_path": r.pose_path,
                "log_path": r.log_path,
            }
            writer.writerow(row)
            rows.append(row)
    return rows


def _write_score_distribution(results: list[ResultRow], *, out_path: Path, bin_width: float = 0.5) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    scores = [r.score for r in results]
    if not scores:
        out_path.write_text("bin_start,bin_end,count\n")
        return

    mn = min(scores)
    mx = max(scores)
    start = math.floor(mn / bin_width) * bin_width
    end = math.ceil(mx / bin_width) * bin_width

    bins: dict[float, int] = {}
    x = start
    while x < end + 1e-9:
        bins[round(x, 6)] = 0
        x += bin_width

    for s in scores:
        b = math.floor((s - start) / bin_width) * bin_width + start
        b = round(b, 6)
        if b not in bins:
            bins[b] = 0
        bins[b] += 1

    with out_path.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["bin_start", "bin_end", "count"])
        for b in sorted(bins.keys()):
            writer.writerow([f"{b:.2f}", f"{(b + bin_width):.2f}", str(bins[b])])


def _write_summary(
    *,
    results: list[ResultRow],
    top_rows: list[dict[str, str]],
    out_path: Path,
) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    scores = [r.score for r in results]
    total = len(results)

    if scores:
        mn = min(scores)
        mx = max(scores)
        mean = statistics.mean(scores)
    else:
        mn = mx = mean = float("nan")

    lines: list[str] = []
    lines.append(f"Total ligands screened: {total}")
    if scores:
        lines.append(f"Score range (kcal/mol): min={mn:.3f}, max={mx:.3f}, mean={mean:.3f}")
    else:
        lines.append("Score range (kcal/mol): n/a (no scores)")
    lines.append("")
    lines.append("Top 10 hits:")
    for row in top_rows[:10]:
        chembl_id = row.get("chembl_id", "")
        score = row.get("score_kcal_mol", "")
        mw = row.get("mw", "")
        logp = row.get("logp", "")
        lines.append(f"- {chembl_id}\tscore={score}\tmw={mw}\tlogp={logp}")

    out_path.write_text("\n".join(lines) + "\n")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Analyze docking results and generate reporting-ready outputs.")
    parser.add_argument("--results", type=Path, required=True, help="Path to results.csv from docking.")
    parser.add_argument("--chembl-metadata", type=Path, required=True, help="Path to chembl_subset.csv metadata.")
    parser.add_argument("--top-n", type=int, default=20, help="Number of top hits to write.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    results_path = args.results.resolve() if args.results.is_absolute() else (project_root / args.results).resolve()
    meta_path = (
        args.chembl_metadata.resolve() if args.chembl_metadata.is_absolute() else (project_root / args.chembl_metadata).resolve()
    )
    if not results_path.exists():
        logger.error("Results file not found: %s", results_path)
        return 2
    if not meta_path.exists():
        logger.error("ChEMBL metadata file not found: %s", meta_path)
        return 2
    if args.top_n <= 0:
        logger.error("--top-n must be a positive integer.")
        return 2

    results = _read_results(results_path)
    if not results:
        logger.error("No rows found in results file: %s", results_path)
        return 2
    meta = _read_chembl_metadata(meta_path)

    analysis_dir = results_path.parent / "analysis"
    top_hits_path = analysis_dir / "top_hits.csv"
    dist_path = analysis_dir / "score_distribution.csv"
    summary_path = analysis_dir / "summary.txt"

    top_rows = _write_top_hits(results, meta, out_path=top_hits_path, top_n=args.top_n)
    _write_score_distribution(results, out_path=dist_path)
    _write_summary(results=results, top_rows=top_rows, out_path=summary_path)

    logger.info("Wrote: %s", top_hits_path)
    logger.info("Wrote: %s", dist_path)
    logger.info("Wrote: %s", summary_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

