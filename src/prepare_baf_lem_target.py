#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import math
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import yaml

import fetch_pdb


@dataclass(frozen=True)
class Atom:
    record: str
    chain: str
    resseq: int
    icode: str
    resname: str
    x: float
    y: float
    z: float
    line: str

    @property
    def residue_id(self) -> tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("prepare_baf_lem_target")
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


def _parse_pdb_atoms(pdb_text: str) -> list[Atom]:
    atoms: list[Atom] = []
    for line in pdb_text.splitlines():
        if not (line.startswith("ATOM") or line.startswith("HETATM")):
            continue
        altloc = line[16:17]
        if altloc not in {" ", "A", ""}:
            continue
        chain = line[21:22].strip()
        if not chain:
            continue
        resname = line[17:20].strip()
        try:
            resseq = int(line[22:26].strip())
        except Exception:
            continue
        icode = line[26:27].strip()
        try:
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
        except Exception:
            continue
        atoms.append(
            Atom(
                record=line[:6].strip(),
                chain=chain,
                resseq=resseq,
                icode=icode,
                resname=resname,
                x=x,
                y=y,
                z=z,
                line=line.rstrip("\n"),
            )
        )
    return atoms


def _cell_index(x: float, y: float, z: float, *, cell: float) -> tuple[int, int, int]:
    return (math.floor(x / cell), math.floor(y / cell), math.floor(z / cell))


def _build_spatial_hash(coords: Iterable[tuple[float, float, float]], *, cell: float) -> dict[tuple[int, int, int], list[tuple[float, float, float]]]:
    grid: dict[tuple[int, int, int], list[tuple[float, float, float]]] = {}
    for (x, y, z) in coords:
        key = _cell_index(x, y, z, cell=cell)
        grid.setdefault(key, []).append((x, y, z))
    return grid


def _within_cutoff(
    x: float,
    y: float,
    z: float,
    *,
    lem_grid: dict[tuple[int, int, int], list[tuple[float, float, float]]],
    cell: float,
    cutoff2: float,
) -> bool:
    (cx, cy, cz) = _cell_index(x, y, z, cell=cell)
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                pts = lem_grid.get((cx + dx, cy + dy, cz + dz))
                if not pts:
                    continue
                for (lx, ly, lz) in pts:
                    dd = (x - lx) ** 2 + (y - ly) ** 2 + (z - lz) ** 2
                    if dd <= cutoff2:
                        return True
    return False


def compute_interface_atoms(
    atoms: list[Atom],
    *,
    chain_baf: str,
    chain_lem: str,
    cutoff_angstrom: float = 5.0,
) -> tuple[list[Atom], set[tuple[str, int, str]]]:
    baf_atoms = [a for a in atoms if a.chain == chain_baf]
    lem_coords = [(a.x, a.y, a.z) for a in atoms if a.chain == chain_lem]
    if not baf_atoms:
        raise ValueError(f"No atoms found for BAF chain '{chain_baf}'.")
    if not lem_coords:
        raise ValueError(f"No atoms found for LEM chain '{chain_lem}'.")

    cell = float(cutoff_angstrom)
    cutoff2 = float(cutoff_angstrom) ** 2
    lem_grid = _build_spatial_hash(lem_coords, cell=cell)

    interface_atoms: list[Atom] = []
    interface_residues: set[tuple[str, int, str]] = set()
    for a in baf_atoms:
        if _within_cutoff(a.x, a.y, a.z, lem_grid=lem_grid, cell=cell, cutoff2=cutoff2):
            interface_atoms.append(a)
            interface_residues.add(a.residue_id)
    if not interface_atoms:
        raise ValueError("No interface atoms found (check chain IDs and cutoff).")
    return interface_atoms, interface_residues


def _bbox(coords: Iterable[tuple[float, float, float]]) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    xs: list[float] = []
    ys: list[float] = []
    zs: list[float] = []
    for (x, y, z) in coords:
        xs.append(x)
        ys.append(y)
        zs.append(z)
    if not xs:
        raise ValueError("No coordinates for bounding box.")
    return (min(xs), min(ys), min(zs)), (max(xs), max(ys), max(zs))


def _round1(x: float) -> float:
    return round(x, 1)


def compute_grid_from_interface(interface_atoms: list[Atom], *, padding: float) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    coords = [(a.x, a.y, a.z) for a in interface_atoms]
    (min_x, min_y, min_z), (max_x, max_y, max_z) = _bbox(coords)
    center = ((min_x + max_x) / 2.0, (min_y + max_y) / 2.0, (min_z + max_z) / 2.0)
    size = (
        (max_x - min_x) + 2.0 * padding,
        (max_y - min_y) + 2.0 * padding,
        (max_z - min_z) + 2.0 * padding,
    )
    return (tuple(_round1(c) for c in center), tuple(_round1(s) for s in size))


def _write_pdb_from_atoms(atoms: list[Atom], *, out_path: Path, header: str | None = None) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    if header:
        lines.append(f"HEADER    {header}")
    lines.extend([a.line for a in atoms])
    lines.append("END")
    out_path.write_text("\n".join(lines) + "\n")


def _write_baf_chain_pdb(all_atoms: list[Atom], *, chain_baf: str, out_path: Path) -> None:
    baf_atoms = [a for a in all_atoms if a.chain == chain_baf]
    if not baf_atoms:
        raise ValueError(f"No atoms found for BAF chain '{chain_baf}'.")
    _write_pdb_from_atoms(baf_atoms, out_path=out_path, header=f"BAF chain {chain_baf} extracted")


def _write_docking_config(
    *,
    config_path: Path,
    receptor_pdbqt: Path,
    center: tuple[float, float, float],
    size: tuple[float, float, float],
    run_dir: Path,
) -> None:
    (cx, cy, cz) = center
    (sx, sy, sz) = size
    cfg = {
        "vina": {"executable": "vina", "exhaustiveness": 8, "num_modes": 9, "energy_range": 3},
        "receptor": {"path": str(receptor_pdbqt)},
        "grid": {"center": [cx, cy, cz], "size": [sx, sy, sz]},
        "ligands": {"input_dir": "data/ligands_pdbqt", "pattern": "*.pdbqt"},
        "output": {"run_dir": str(run_dir), "results_csv": "results.csv", "log_file": "docking.log", "keep_top_n": 20},
    }
    config_path.parent.mkdir(parents=True, exist_ok=True)
    config_path.write_text(yaml.safe_dump(cfg, sort_keys=False))


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Prepare an interface-focused BAF–LEM docking target from a complex structure (e.g., PDB 2ODG).")
    parser.add_argument("--pdb-id", type=str, default="2ODG", help="PDB id (default: 2ODG).")
    parser.add_argument("--output-dir", type=Path, default=Path("data/receptor"), help="Output directory for receptor files.")
    parser.add_argument("--chain-baf", type=str, default="A", help="BAF chain identifier (default: A).")
    parser.add_argument("--chain-lem", type=str, default="B", help="LEM chain identifier (default: B).")
    parser.add_argument("--padding", type=float, default=6.0, help="Padding (Angstrom) around interface bounding box.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing outputs.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    pdb_id = args.pdb_id.strip().upper()
    out_dir = _resolve(project_root, args.output_dir)
    chain_baf = args.chain_baf.strip()
    chain_lem = args.chain_lem.strip()
    if not chain_baf or not chain_lem or len(chain_baf) != 1 or len(chain_lem) != 1:
        logger.error("chain IDs must be single characters (e.g., A, B).")
        return 2
    if args.padding < 0:
        logger.error("--padding must be >= 0.")
        return 2

    baf_lem_pdb = out_dir / f"BAF_LEM_{pdb_id}.pdb"
    receptor_pdb = out_dir / "BAF_LEM_interface.pdb"
    receptor_pdbqt = out_dir / "BAF_LEM_interface.pdbqt"
    interface_atoms_pdb = out_dir / "BAF_LEM_interface_atoms.pdb"
    config_path = _resolve(project_root, Path("configs/docking_baf_lem.yaml"))

    # Step 1: fetch structure
    if baf_lem_pdb.exists() and not args.overwrite:
        logger.info("Structure already exists (skipping fetch): %s", baf_lem_pdb)
        pdb_text = baf_lem_pdb.read_text(errors="replace")
    else:
        try:
            stats = fetch_pdb.fetch_pdb(pdb_id=pdb_id, output_path=baf_lem_pdb, logger=logger)
            logger.info("Saved: %s (atoms=%d, chains=%d)", baf_lem_pdb, stats.atoms, stats.chains)
            pdb_text = baf_lem_pdb.read_text(errors="replace")
        except Exception as exc:
            logger.error("Fetch failed: %s", exc)
            return 1

    # Step 2: interface identification
    atoms = _parse_pdb_atoms(pdb_text)
    try:
        interface_atoms, interface_residues = compute_interface_atoms(
            atoms,
            chain_baf=chain_baf,
            chain_lem=chain_lem,
            cutoff_angstrom=5.0,
        )
    except Exception as exc:
        logger.error("%s", exc)
        return 2

    logger.info("Interface residues (BAF chain %s within 5Å of LEM chain %s): %d", chain_baf, chain_lem, len(interface_residues))
    logger.info("Interface atoms: %d", len(interface_atoms))

    # Step 3: grid box
    center, size = compute_grid_from_interface(interface_atoms, padding=float(args.padding))
    logger.info("Grid center: %s", center)
    logger.info("Grid size  : %s", size)

    # Step 4: prepare receptor PDBQT from BAF chain only
    try:
        _write_baf_chain_pdb(atoms, chain_baf=chain_baf, out_path=receptor_pdb)
        _write_pdb_from_atoms(interface_atoms, out_path=interface_atoms_pdb, header="BAF interface atoms (for visualization)")
    except Exception as exc:
        logger.error("%s", exc)
        return 2

    cmd = [
        sys.executable,
        str(Path(__file__).resolve().parent / "prepare_receptor.py"),
        "--input-pdb",
        str(receptor_pdb),
        "--output-pdbqt",
        str(receptor_pdbqt),
    ]
    if args.overwrite:
        cmd.append("--overwrite")
    if args.verbose:
        cmd.append("--verbose")

    logger.info("Preparing receptor PDBQT...")
    logger.debug("Running: %s", " ".join(cmd))
    completed = subprocess.run(cmd, text=True, capture_output=True, check=False)
    if completed.stdout.strip():
        logger.info("%s", completed.stdout.rstrip())
    if completed.stderr.strip():
        logger.warning("%s", completed.stderr.rstrip())
    if completed.returncode != 0:
        logger.error("prepare_receptor.py failed (exit=%d).", completed.returncode)
        return 1
    if not receptor_pdbqt.exists():
        logger.error("Expected receptor PDBQT not found: %s", receptor_pdbqt)
        return 1

    # Write config with interface box.
    _write_docking_config(
        config_path=config_path,
        receptor_pdbqt=Path("data/receptor/BAF_LEM_interface.pdbqt"),
        center=center,
        size=size,
        run_dir=Path("runs/chembl_screen_baf_lem"),
    )
    logger.info("Wrote docking config: %s", config_path)

    if not config_path.exists():
        logger.error("Expected config not found: %s", config_path)
        return 1

    logger.info("Ready:")
    logger.info("  receptor: %s", receptor_pdbqt)
    logger.info("  config  : %s", config_path)
    print("\n# Paste/verify this grid in configs/docking_baf_lem.yaml\ngrid:\n  center: [%0.1f, %0.1f, %0.1f]\n  size: [%0.1f, %0.1f, %0.1f]\n" % (*center, *size))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

