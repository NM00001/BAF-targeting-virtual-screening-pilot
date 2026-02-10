#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import sys
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class PdbStats:
    atoms: int
    chains: int


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("fetch_pdb")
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


def _validate_pdb_id(pdb_id: str) -> str:
    normalized = pdb_id.strip().upper()
    if len(normalized) != 4 or not normalized.isalnum():
        raise ValueError(f"Invalid PDB id '{pdb_id}'. Expected 4 alphanumeric characters (e.g., 1CI4).")
    return normalized


def _download_text(url: str, *, timeout_s: int = 30) -> str:
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": "baf-docking-pilot/1.0 (+https://github.com/)",
            "Accept": "text/plain,*/*",
        },
    )
    with urllib.request.urlopen(req, timeout=timeout_s) as resp:
        data = resp.read()
    return data.decode("utf-8", errors="replace")


def _pdb_stats(pdb_text: str) -> PdbStats:
    atoms = 0
    chains: set[str] = set()
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            atoms += 1
            chain_id = line[21:22].strip()
            if chain_id:
                chains.add(chain_id)
    return PdbStats(atoms=atoms, chains=len(chains))


def _validate_pdb_text(pdb_text: str, *, pdb_id: str) -> PdbStats:
    if not pdb_text.strip():
        raise ValueError("Downloaded file is empty.")
    head = pdb_text.lstrip()[:200].lower()
    if "<html" in head or "<!doctype html" in head:
        raise ValueError("Downloaded content looks like HTML (likely an error page).")

    stats = _pdb_stats(pdb_text)
    if stats.atoms == 0:
        raise ValueError("Downloaded content contains no ATOM/HETATM records; not a valid PDB for docking.")

    # Soft integrity check: HEADER often contains the PDB id but not guaranteed.
    # We don't hard-fail on missing HEADER to keep the script flexible.
    if pdb_id.lower() not in head and not pdb_text.startswith(("HEADER", "ATOM", "HETATM")):
        raise ValueError("Downloaded content does not look like a PDB file (unexpected first lines).")

    return stats


def fetch_pdb(*, pdb_id: str, output_path: Path, logger: logging.Logger) -> PdbStats:
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    logger.info("Downloading: %s", url)
    try:
        pdb_text = _download_text(url)
    except urllib.error.HTTPError as exc:
        raise RuntimeError(f"HTTP error downloading {pdb_id}: {exc.code} {exc.reason}") from exc
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Network error downloading {pdb_id}: {exc.reason}") from exc

    stats = _validate_pdb_text(pdb_text, pdb_id=pdb_id)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(pdb_text)
    return stats


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Download a PDB structure from RCSB and save as a .pdb file.")
    parser.add_argument("--pdb-id", type=str, required=True, help="PDB id (e.g., 1CI4).")
    parser.add_argument("--output", type=Path, required=True, help="Output PDB path.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite output if it exists.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    try:
        pdb_id = _validate_pdb_id(args.pdb_id)
    except Exception as exc:
        logger.error("%s", exc)
        return 2

    output_path = _resolve_path(project_root, args.output)
    if output_path.exists() and not args.overwrite:
        logger.error("Output already exists (use --overwrite): %s", output_path)
        return 2

    try:
        stats = fetch_pdb(pdb_id=pdb_id, output_path=output_path, logger=logger)
    except Exception as exc:
        logger.error("%s", exc)
        return 1

    logger.info("Saved: %s", output_path)
    logger.info("Atoms: %d | Chains: %d", stats.atoms, stats.chains)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

