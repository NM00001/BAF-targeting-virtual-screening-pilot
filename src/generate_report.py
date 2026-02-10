#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import logging
import os
import shutil
import statistics
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class DockingRow:
    ligand_id: str
    score: float
    rank: int


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("generate_report")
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


def _read_results(results_path: Path) -> list[DockingRow]:
    rows: list[DockingRow] = []
    with results_path.open() as f:
        reader = csv.DictReader(f)
        for r in reader:
            ligand_id = (r.get("ligand_id") or "").strip()
            score_s = (r.get("score_kcal_mol") or "").strip()
            rank_s = (r.get("rank") or "").strip()
            if not ligand_id or not score_s:
                continue
            try:
                score = float(score_s)
            except Exception:
                continue
            try:
                rank = int(rank_s) if rank_s else 0
            except Exception:
                rank = 0
            rows.append(DockingRow(ligand_id=ligand_id, score=score, rank=rank))
    return rows


def _read_metadata(metadata_path: Path) -> dict[str, dict[str, str]]:
    meta: dict[str, dict[str, str]] = {}
    with metadata_path.open() as f:
        reader = csv.DictReader(f)
        for r in reader:
            chembl_id = (r.get("chembl_id") or "").strip()
            if not chembl_id:
                continue
            meta[chembl_id] = {k: (v or "").strip() for k, v in r.items()}
    return meta


def _detect_structure_id(project_root: Path) -> str:
    # Prefer interface complex if present.
    baf_lem_2odg = project_root / "data/receptor/BAF_LEM_2ODG.pdb"
    if baf_lem_2odg.exists():
        return "PDB 2ODG"

    baf_pdb = project_root / "data/receptor/BAF.pdb"
    if baf_pdb.exists():
        text = baf_pdb.read_text(errors="replace")
        for pdb_id in ("1CI4", "2ODG"):
            if pdb_id in text:
                return f"PDB {pdb_id}"

    return "PDB 2ODG or 1CI4"


def _detect_vina_version() -> str:
    vina = shutil.which("vina")
    if not vina:
        return "AutoDock Vina"
    try:
        import subprocess

        out = subprocess.run([vina, "--version"], text=True, capture_output=True, check=False, timeout=5)
        first = (out.stdout or out.stderr or "").splitlines()[:1]
        if first:
            return first[0].strip()
    except Exception:
        pass
    return "AutoDock Vina"


def _write_top_hits_csv(
    *,
    docking: list[DockingRow],
    metadata: dict[str, dict[str, str]],
    out_path: Path,
    top_n: int,
) -> list[dict[str, str]]:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    docking_sorted = sorted(docking, key=lambda r: r.score)[:top_n]
    fieldnames = ["rank", "chembl_id", "score_kcal_mol", "molecular_weight", "logP", "smiles"]

    rows: list[dict[str, str]] = []
    with out_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for i, r in enumerate(docking_sorted, start=1):
            m = metadata.get(r.ligand_id, {})
            row = {
                "rank": str(i),
                "chembl_id": r.ligand_id,
                "score_kcal_mol": f"{r.score:.3f}",
                "molecular_weight": m.get("mw", ""),
                "logP": m.get("logp", ""),
                "smiles": m.get("smiles", ""),
            }
            writer.writerow(row)
            rows.append(row)
    return rows


def _plot_score_distribution(*, scores: list[float], out_png: Path, logger: logging.Logger) -> bool:
    out_png.parent.mkdir(parents=True, exist_ok=True)
    try:
        # Avoid writing matplotlib cache into the repo (especially `results/`).
        mpl_cache = Path(tempfile.gettempdir()) / "baf_docking_mplconfig"
        mpl_cache.mkdir(parents=True, exist_ok=True)
        os.environ.setdefault("MPLCONFIGDIR", str(mpl_cache))
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt  # type: ignore
    except Exception:
        return False

    if not scores:
        return False

    plt.figure(figsize=(6, 4))
    plt.hist(scores, bins=30, edgecolor="black")
    plt.xlabel("Docking score (kcal/mol)")
    plt.ylabel("Count")
    plt.title("BAF docking score distribution")
    plt.tight_layout()
    plt.savefig(out_png, dpi=200)
    logger.info("Wrote: %s", out_png)
    return True


def _format_table_md(rows: list[dict[str, str]]) -> str:
    headers = ["rank", "chembl_id", "score_kcal_mol", "molecular_weight", "logP"]
    lines = []
    lines.append("| " + " | ".join(headers) + " |")
    lines.append("| " + " | ".join(["---"] * len(headers)) + " |")
    for r in rows:
        lines.append("| " + " | ".join(r.get(h, "") for h in headers) + " |")
    return "\n".join(lines)


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Generate a concise scientific report from BAF screening results.")
    parser.add_argument("--results", type=Path, required=True, help="Docking results CSV (from run_vina/run_screening).")
    parser.add_argument("--metadata", type=Path, required=True, help="ChEMBL metadata CSV (chembl_subset.csv).")
    parser.add_argument("--output", type=Path, required=True, help="Output report path (e.g., runs/chembl_screen/report.txt).")
    parser.add_argument("--top-n", type=int, default=10, help="Number of top hits to include.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    results_path = _resolve(project_root, args.results)
    metadata_path = _resolve(project_root, args.metadata)
    report_txt = _resolve(project_root, args.output)
    report_md = report_txt.with_suffix(".md")

    if not results_path.exists():
        logger.error("Results file not found: %s", results_path)
        return 2
    if not metadata_path.exists():
        logger.error("Metadata file not found: %s", metadata_path)
        return 2
    if args.top_n <= 0:
        logger.error("--top-n must be a positive integer.")
        return 2

    docking = _read_results(results_path)
    if not docking:
        logger.error("No docking rows found in: %s", results_path)
        return 2

    metadata = _read_metadata(metadata_path)
    scores = [r.score for r in docking]

    mn = min(scores)
    mx = max(scores)
    mean = statistics.mean(scores)
    median = statistics.median(scores)
    stdev = statistics.pstdev(scores) if len(scores) > 1 else 0.0

    run_dir = report_txt.parent
    top_hits_csv = run_dir / "top_hits.csv"
    score_png = run_dir / "score_distribution.png"

    top_rows = _write_top_hits_csv(docking=docking, metadata=metadata, out_path=top_hits_csv, top_n=args.top_n)
    plotted = _plot_score_distribution(scores=scores, out_png=score_png, logger=logger)
    if not plotted:
        logger.warning("matplotlib not available; score_distribution.png not generated.")

    structure = _detect_structure_id(project_root)
    vina_version = _detect_vina_version()

    threshold = -7.0
    if mn <= threshold:
        interpret = (
            f"The screening identified several compounds with predicted binding affinity below {threshold:.0f} kcal/mol, "
            "suggesting potential interaction with the BAF–LEM interface.\n\n"
            "These results support the feasibility of targeting nuclear envelope protein interactions using small molecules.\n"
        )
    else:
        interpret = (
            "The screening produced a ranked list of compounds with predicted binding affinities in a moderate range.\n\n"
            "These results provide a starting point for follow-up: visual inspection of poses, rescoring, and/or focused library design "
            "around the top-ranked chemotypes.\n"
        )

    report_txt.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    lines.append("BAF–LEM Screening Report")
    lines.append("========================")
    lines.append("")
    lines.append("A. Screening summary")
    lines.append("--------------------")
    lines.append("Target: Barrier-to-Autointegration Factor (BAF)")
    lines.append(f"Structure: {structure}")
    lines.append(f"Ligands screened: {len(docking)}")
    lines.append(f"Docking software: {vina_version}")
    lines.append("")
    lines.append("B. Score statistics (kcal/mol)")
    lines.append("------------------------------")
    lines.append(f"min:    {mn:.3f}")
    lines.append(f"max:    {mx:.3f}")
    lines.append(f"mean:   {mean:.3f}")
    lines.append(f"median: {median:.3f}")
    lines.append(f"std:    {stdev:.3f}")
    lines.append("")
    lines.append("C. Top hits")
    lines.append("-----------")
    lines.append("rank\tchembl_id\tscore_kcal_mol\tmolecular_weight\tlogP")
    for r in top_rows:
        lines.append(
            f"{r.get('rank','')}\t{r.get('chembl_id','')}\t{r.get('score_kcal_mol','')}\t{r.get('molecular_weight','')}\t{r.get('logP','')}"
        )
    lines.append("")
    lines.append("D. Interpretation (template)")
    lines.append("----------------------------")
    lines.append(interpret.rstrip())
    report_txt.write_text("\n".join(lines) + "\n")
    logger.info("Wrote: %s", report_txt)

    md = []
    md.append("# BAF–LEM Screening Report")
    md.append("")
    md.append("## A. Screening summary")
    md.append("- Target: Barrier-to-Autointegration Factor (BAF)")
    md.append(f"- Structure: {structure}")
    md.append(f"- Ligands screened: {len(docking)}")
    md.append(f"- Docking software: {vina_version}")
    md.append("")
    md.append("## B. Score statistics (kcal/mol)")
    md.append(f"- min: `{mn:.3f}`")
    md.append(f"- max: `{mx:.3f}`")
    md.append(f"- mean: `{mean:.3f}`")
    md.append(f"- median: `{median:.3f}`")
    md.append(f"- std: `{stdev:.3f}`")
    md.append("")
    md.append("## C. Top hits")
    md.append(_format_table_md(top_rows))
    md.append("")
    md.append("## D. Interpretation (template)")
    md.append(interpret.rstrip())
    report_md.write_text("\n".join(md) + "\n")
    logger.info("Wrote: %s", report_md)

    logger.info("Wrote: %s", top_hits_csv)
    if plotted:
        logger.info("Wrote: %s", score_png)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
