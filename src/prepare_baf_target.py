#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import subprocess
import sys
from pathlib import Path


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("prepare_baf_target")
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


def _run_step(cmd: list[str], *, logger: logging.Logger, step_name: str) -> None:
    logger.info("==> %s", step_name)
    logger.debug("Running: %s", " ".join(cmd))
    completed = subprocess.run(cmd, text=True, capture_output=True, check=False)
    if completed.stdout.strip():
        logger.info("%s", completed.stdout.rstrip())
    if completed.stderr.strip():
        logger.warning("%s", completed.stderr.rstrip())
    if completed.returncode != 0:
        raise RuntimeError(f"{step_name} failed (exit={completed.returncode}).")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Fetch + prepare a BAF receptor target and compute a docking box snippet.")
    parser.add_argument("--pdb-id", type=str, default="1CI4", help="PDB id to fetch (default: 1CI4).")
    parser.add_argument("--receptor-pdb", type=Path, default=Path("data/receptor/BAF.pdb"), help="Output receptor PDB.")
    parser.add_argument(
        "--receptor-pdbqt",
        type=Path,
        default=Path("data/receptor/BAF.pdbqt"),
        help="Output receptor PDBQT.",
    )
    parser.add_argument(
        "--reference-ligand",
        type=Path,
        default=Path("data/reference/reference_ligand.sdf"),
        help="Optional reference ligand for grid computation.",
    )
    parser.add_argument("--padding", type=float, default=8.0, help="Padding (Angstrom) used for grid computation.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing receptor outputs.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    receptor_pdb = _resolve(project_root, args.receptor_pdb)
    receptor_pdbqt = _resolve(project_root, args.receptor_pdbqt)
    reference_ligand = _resolve(project_root, args.reference_ligand)

    scripts_dir = Path(__file__).resolve().parent
    fetch_pdb = scripts_dir / "fetch_pdb.py"
    prepare_receptor = scripts_dir / "prepare_receptor.py"
    compute_grid = scripts_dir / "compute_grid.py"

    try:
        if receptor_pdb.exists() and not args.overwrite:
            logger.info("==> Fetch structure")
            logger.info("Receptor PDB already exists (skipping fetch): %s", receptor_pdb)
        else:
            _run_step(
                [
                    sys.executable,
                    str(fetch_pdb),
                    "--pdb-id",
                    args.pdb_id,
                    "--output",
                    str(receptor_pdb),
                    *([] if not args.overwrite else ["--overwrite"]),
                    *([] if not args.verbose else ["--verbose"]),
                ],
                logger=logger,
                step_name="Fetch structure",
            )
        if not receptor_pdb.exists():
            raise RuntimeError(f"Expected receptor PDB not found: {receptor_pdb}")

        if receptor_pdbqt.exists() and not args.overwrite:
            logger.info("==> Prepare receptor PDBQT")
            logger.info("Receptor PDBQT already exists (skipping prep): %s", receptor_pdbqt)
        else:
            _run_step(
                [
                    sys.executable,
                    str(prepare_receptor),
                    "--input-pdb",
                    str(receptor_pdb),
                    "--output-pdbqt",
                    str(receptor_pdbqt),
                    *([] if not args.overwrite else ["--overwrite"]),
                    *([] if not args.verbose else ["--verbose"]),
                ],
                logger=logger,
                step_name="Prepare receptor PDBQT",
            )
        if not receptor_pdbqt.exists():
            raise RuntimeError(f"Expected receptor PDBQT not found: {receptor_pdbqt}")

        if reference_ligand.exists():
            logger.info("Grid mode: reference ligand (%s)", reference_ligand)
            cmd = [
                sys.executable,
                str(compute_grid),
                "--reference-ligand",
                str(reference_ligand),
                "--padding",
                str(args.padding),
            ]
        else:
            logger.info("Grid mode: whole protein bounding box (no reference ligand found at %s)", reference_ligand)
            cmd = [
                sys.executable,
                str(compute_grid),
                "--reference-ligand",
                str(receptor_pdb),
                "--padding",
                str(args.padding),
            ]

        logger.info("==> Compute grid snippet")
        logger.debug("Running: %s", " ".join(cmd))
        grid = subprocess.run(cmd, text=True, capture_output=True, check=False)
        if grid.returncode != 0:
            logger.error("%s", (grid.stdout or "").rstrip())
            logger.error("%s", (grid.stderr or "").rstrip())
            raise RuntimeError(f"Compute grid snippet failed (exit={grid.returncode}).")

        snippet = (grid.stdout or "").strip()
        if not snippet.startswith("grid:"):
            raise RuntimeError("Compute grid did not produce a grid YAML snippet.")

        print("\n# Paste this into your configs/docking.yaml\n" + snippet + "\n")
        logger.info("Target ready:")
        logger.info("  %s", receptor_pdb)
        logger.info("  %s", receptor_pdbqt)
        return 0
    except Exception as exc:
        logger.error("%s", exc)
        return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
