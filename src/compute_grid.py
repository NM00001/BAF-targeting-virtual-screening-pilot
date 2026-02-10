#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


@dataclass(frozen=True)
class Box:
    center: tuple[float, float, float]
    size: tuple[float, float, float]


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("compute_grid")
    logger.handlers.clear()
    logger.propagate = False
    logger.setLevel(logging.DEBUG)

    handler = logging.StreamHandler()
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(handler)
    return logger


def _round1(x: float) -> float:
    return round(x, 1)


def _bbox(coords: Iterable[tuple[float, float, float]]) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    xs: list[float] = []
    ys: list[float] = []
    zs: list[float] = []
    for (x, y, z) in coords:
        xs.append(float(x))
        ys.append(float(y))
        zs.append(float(z))
    if not xs:
        raise ValueError("No coordinates found.")
    return (min(xs), min(ys), min(zs)), (max(xs), max(ys), max(zs))


def box_from_reference(coords: list[tuple[float, float, float]], *, padding: float) -> Box:
    (min_x, min_y, min_z), (max_x, max_y, max_z) = _bbox(coords)
    center = ((min_x + max_x) / 2.0, (min_y + max_y) / 2.0, (min_z + max_z) / 2.0)
    size = (
        (max_x - min_x) + 2.0 * padding,
        (max_y - min_y) + 2.0 * padding,
        (max_z - min_z) + 2.0 * padding,
    )
    return Box(center=tuple(_round1(c) for c in center), size=tuple(_round1(s) for s in size))


def _read_pdbqt_coords(path: Path) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("ATOM") or line.startswith("HETATM"):
            # PDB/PDBQT fixed columns: x[30:38], y[38:46], z[46:54]
            try:
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
            except Exception:
                continue
            coords.append((x, y, z))
    return coords


def _read_mol2_coords(path: Path) -> list[tuple[float, float, float]]:
    coords: list[tuple[float, float, float]] = []
    lines = path.read_text(errors="replace").splitlines()
    in_atoms = False
    for line in lines:
        if line.strip().upper() == "@<TRIPOS>ATOM":
            in_atoms = True
            continue
        if line.strip().upper().startswith("@<TRIPOS>") and in_atoms:
            break
        if not in_atoms:
            continue
        parts = line.split()
        if len(parts) < 5:
            continue
        try:
            x = float(parts[2])
            y = float(parts[3])
            z = float(parts[4])
        except Exception:
            continue
        coords.append((x, y, z))
    return coords


def _read_sdf_v2000_coords(path: Path) -> list[tuple[float, float, float]]:
    """
    Minimal SDF V2000 coordinate reader.
    If parsing fails (e.g., V3000), callers should fall back to RDKit.
    """
    lines = path.read_text(errors="replace").splitlines()
    if len(lines) < 4:
        return []
    counts = lines[3]
    try:
        natoms = int(counts[0:3].strip())
    except Exception:
        return []
    coords: list[tuple[float, float, float]] = []
    atom_start = 4
    atom_end = atom_start + natoms
    if atom_end > len(lines):
        return []
    for line in lines[atom_start:atom_end]:
        try:
            x = float(line[0:10].strip())
            y = float(line[10:20].strip())
            z = float(line[20:30].strip())
        except Exception:
            continue
        coords.append((x, y, z))
    return coords


def _read_with_rdkit(path: Path) -> list[tuple[float, float, float]]:
    from rdkit import Chem  # type: ignore[import-not-found]

    ext = path.suffix.lower()
    mol = None
    if ext == ".sdf":
        supplier = Chem.SDMolSupplier(str(path), removeHs=False)
        mol = supplier[0] if supplier and len(supplier) else None
    elif ext == ".mol2":
        mol = Chem.MolFromMol2File(str(path), sanitize=True, removeHs=False)
    else:
        raise ValueError(f"RDKit reader does not support extension: {ext}")

    if mol is None or mol.GetNumConformers() == 0:
        raise ValueError("RDKit could not read coordinates from reference ligand.")

    conf = mol.GetConformer(0)
    coords: list[tuple[float, float, float]] = []
    for i in range(mol.GetNumAtoms()):
        pos = conf.GetAtomPosition(i)
        coords.append((float(pos.x), float(pos.y), float(pos.z)))
    return coords


def read_reference_coords(path: Path, *, logger: logging.Logger) -> list[tuple[float, float, float]]:
    ext = path.suffix.lower()
    if ext in {".pdbqt", ".pdb"}:
        coords = _read_pdbqt_coords(path)
        if not coords:
            raise ValueError(f"No atom coordinates found in {path}")
        return coords

    if ext == ".mol2":
        coords = _read_mol2_coords(path)
        if coords:
            return coords
        logger.debug("MOL2 parsing failed; trying RDKit.")
        return _read_with_rdkit(path)

    if ext == ".sdf":
        coords = _read_sdf_v2000_coords(path)
        if coords:
            return coords
        logger.debug("SDF V2000 parsing failed (possibly V3000); trying RDKit.")
        return _read_with_rdkit(path)

    raise ValueError(f"Unsupported reference extension: {ext} (use .sdf, .mol2, .pdbqt, .pdb)")


def _format_yaml_snippet(box: Box) -> str:
    (cx, cy, cz) = box.center
    (sx, sy, sz) = box.size
    return (
        "grid:\n"
        f"  center: [{cx:.1f}, {cy:.1f}, {cz:.1f}]\n"
        f"  size: [{sx:.1f}, {sy:.1f}, {sz:.1f}]\n"
    )


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Compute a Vina grid box (YAML snippet) from a reference ligand.")
    parser.add_argument("--reference-ligand", type=Path, default=None, help="Reference ligand (.sdf/.mol2/.pdbqt).")
    parser.add_argument("--padding", type=float, default=6.0, help="Padding (Angstrom) added on each side.")
    parser.add_argument("--center", nargs=3, type=float, default=None, metavar=("X", "Y", "Z"), help="Manual box center.")
    parser.add_argument("--size", nargs=3, type=float, default=None, metavar=("SX", "SY", "SZ"), help="Manual box size.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    if args.reference_ligand is not None:
        ref = args.reference_ligand.resolve() if args.reference_ligand.is_absolute() else (project_root / args.reference_ligand).resolve()
        if not ref.exists():
            logger.error("Reference ligand does not exist: %s", ref)
            return 2
        if args.padding < 0:
            logger.error("--padding must be >= 0.")
            return 2
        try:
            coords = read_reference_coords(ref, logger=logger)
            box = box_from_reference(coords, padding=float(args.padding))
        except Exception as exc:
            logger.error("%s", exc)
            logger.error("Tip: for SDF V3000 or complex MOL2, install RDKit (conda-forge).")
            return 2
        print(_format_yaml_snippet(box), end="")
        return 0

    if args.center is None or args.size is None:
        logger.error("Provide either --reference-ligand OR both --center and --size.")
        return 2

    (cx, cy, cz) = (float(args.center[0]), float(args.center[1]), float(args.center[2]))
    (sx, sy, sz) = (float(args.size[0]), float(args.size[1]), float(args.size[2]))
    if any(not math.isfinite(v) for v in (cx, cy, cz, sx, sy, sz)):
        logger.error("Center/size must be finite numbers.")
        return 2
    if any(v <= 0 for v in (sx, sy, sz)):
        logger.error("Size values must be > 0.")
        return 2

    box = Box(center=(_round1(cx), _round1(cy), _round1(cz)), size=(_round1(sx), _round1(sy), _round1(sz)))
    print(_format_yaml_snippet(box), end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
