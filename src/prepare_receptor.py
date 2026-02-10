#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("prepare_receptor")
    logger.handlers.clear()
    logger.propagate = False
    logger.setLevel(logging.DEBUG)

    handler = logging.StreamHandler()
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(handler)
    return logger


def _resolve_path(project_root: Path, p: Path) -> Path:
    return p.resolve() if p.is_absolute() else (project_root / p).resolve()


def _run_prepare_receptor4(
    *,
    prepare_receptor4: str,
    input_pdb: Path,
    output_pdbqt: Path,
    logger: logging.Logger,
) -> None:
    cmd = [
        prepare_receptor4,
        "-r",
        str(input_pdb),
        "-o",
        str(output_pdbqt),
        "-A",
        "checkhydrogens",
    ]
    logger.info("Method: MGLTools prepare_receptor4.py")
    logger.debug("Running: %s", " ".join(cmd))
    try:
        completed = subprocess.run(cmd, text=True, capture_output=True, check=False, timeout=600)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"prepare_receptor4.py timed out after 600s: {exc}") from exc

    if completed.returncode != 0:
        details = (completed.stderr or completed.stdout or "").strip()
        raise RuntimeError(f"prepare_receptor4.py failed (exit={completed.returncode}): {details}")

    if not output_pdbqt.exists():
        raise RuntimeError(f"prepare_receptor4.py reported success but did not write: {output_pdbqt}")


def _run_obabel_rigid_pdbqt(
    *,
    obabel: str,
    input_pdb: Path,
    output_pdbqt: Path,
    logger: logging.Logger,
) -> None:
    """
    Fallback receptor preparation using OpenBabel:
    - converts PDB -> PDBQT
    - strips ROOT/BRANCH torsion tree blocks to keep a rigid receptor file

    This is a pragmatic pilot fallback; for best reproducibility/compatibility, prefer MGLTools prepare_receptor4.py.
    """
    logger.warning("Method: OpenBabel fallback (pilot). Prefer MGLTools prepare_receptor4.py when available.")
    tmp_pdbqt = output_pdbqt.with_suffix(".tmp.pdbqt")
    if tmp_pdbqt.exists():
        try:
            tmp_pdbqt.unlink()
        except Exception:
            pass

    cmd = [obabel, "-ipdb", str(input_pdb), "-opdbqt", "-O", str(tmp_pdbqt)]
    logger.debug("Running: %s", " ".join(cmd))
    try:
        completed = subprocess.run(cmd, text=True, capture_output=True, check=False, timeout=600)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"obabel timed out after 600s: {exc}") from exc

    if completed.returncode != 0:
        details = (completed.stderr or completed.stdout or "").strip()
        raise RuntimeError(f"obabel failed (exit={completed.returncode}): {details}")
    if not tmp_pdbqt.exists():
        raise RuntimeError(f"obabel reported success but did not write: {tmp_pdbqt}")

    # Vina rigid receptor parser rejects ROOT/BRANCH in receptor; keep only ATOM/HETATM lines.
    lines = []
    for line in tmp_pdbqt.read_text(errors="replace").splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            lines.append(line)

    if not lines:
        raise RuntimeError("OpenBabel fallback produced no ATOM/HETATM records after rigid filtering.")

    output_pdbqt.write_text("\n".join(lines) + "\n")

    try:
        tmp_pdbqt.unlink()
    except Exception:
        pass


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Prepare receptor PDBQT for AutoDock Vina (reproducible, scripted).")
    parser.add_argument("--input-pdb", type=Path, default=Path("data/receptor/receptor.pdb"), help="Input receptor PDB.")
    parser.add_argument(
        "--output-pdbqt",
        type=Path,
        default=Path("data/receptor/receptor.pdbqt"),
        help="Output receptor PDBQT.",
    )
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing output PDBQT.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    input_pdb = _resolve_path(project_root, args.input_pdb)
    output_pdbqt = _resolve_path(project_root, args.output_pdbqt)
    output_pdbqt.parent.mkdir(parents=True, exist_ok=True)

    if not input_pdb.exists():
        logger.error("Input receptor PDB does not exist: %s", input_pdb)
        return 2

    if output_pdbqt.exists() and not args.overwrite:
        logger.error("Output already exists (use --overwrite): %s", output_pdbqt)
        return 2

    if output_pdbqt.exists() and args.overwrite:
        try:
            output_pdbqt.unlink()
        except Exception:
            pass

    prepare_receptor4 = shutil.which("prepare_receptor4.py")
    if prepare_receptor4:
        try:
            _run_prepare_receptor4(
                prepare_receptor4=prepare_receptor4,
                input_pdb=input_pdb,
                output_pdbqt=output_pdbqt,
                logger=logger,
            )
            logger.info("Wrote receptor PDBQT: %s", output_pdbqt)
            return 0
        except Exception as exc:
            logger.error("%s", exc)
            return 1

    obabel = shutil.which("obabel")
    if obabel:
        try:
            _run_obabel_rigid_pdbqt(obabel=obabel, input_pdb=input_pdb, output_pdbqt=output_pdbqt, logger=logger)
            logger.info("Wrote receptor PDBQT (rigid, OpenBabel fallback): %s", output_pdbqt)
            return 0
        except Exception as exc:
            logger.error("%s", exc)
            return 1

    logger.error("No supported receptor preparation tool found.")
    logger.error("Install MGLTools (AutoDockTools) to get prepare_receptor4.py on your PATH.")
    logger.error("Manual example:")
    logger.error("  prepare_receptor4.py -r %s -o %s -A checkhydrogens", input_pdb, output_pdbqt)
    return 2


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
