#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import logging
import shutil
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class Toolchain:
    obabel: str | None
    meeko: bool
    rdkit: bool


@dataclass(frozen=True)
class LigandRecord:
    ligand_id: str
    input_path: Path
    input_label: str
    output_path: Path
    rdkit_mol: Any | None


def _utc_timestamp() -> str:
    return datetime.now(tz=timezone.utc).isoformat(timespec="seconds")


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("prepare_ligands")
    logger.handlers.clear()
    logger.propagate = False
    logger.setLevel(logging.DEBUG)

    handler = logging.StreamHandler()
    handler.setLevel(logging.DEBUG if verbose else logging.INFO)
    handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(handler)
    return logger


def _detect_toolchain() -> Toolchain:
    obabel = shutil.which("obabel")
    try:
        import meeko as _meeko  # noqa: F401

        meeko_ok = True
    except Exception:
        meeko_ok = False

    try:
        from rdkit import Chem as _Chem  # noqa: F401

        rdkit_ok = True
    except Exception:
        rdkit_ok = False

    return Toolchain(obabel=obabel, meeko=meeko_ok, rdkit=rdkit_ok)


def _find_inputs(input_dir: Path, pattern: str) -> list[Path]:
    return sorted([p.resolve() for p in input_dir.glob(pattern) if p.is_file()])


def _safe_ligand_id(stem: str, *, used: set[str]) -> str:
    candidate = stem
    if candidate not in used:
        used.add(candidate)
        return candidate

    i = 2
    while True:
        candidate = f"{stem}_{i}"
        if candidate not in used:
            used.add(candidate)
            return candidate
        i += 1


def _sanitize_id(value: str) -> str:
    cleaned = []
    for ch in value.strip():
        if ch.isalnum() or ch in {"_", "-", "."}:
            cleaned.append(ch)
        else:
            cleaned.append("_")
    s = "".join(cleaned).strip("_")
    return s or "ligand"


def _obabel_convert(
    *,
    obabel: str,
    input_path: Path,
    output_path: Path,
    output_format: str,
    logger: logging.Logger,
) -> None:
    suffix = input_path.suffix.lower().lstrip(".")
    if suffix not in {"sdf", "mol2"}:
        raise ValueError(f"Unsupported input format '{input_path.suffix}'. Use .sdf or .mol2.")

    cmd = [
        obabel,
        f"-i{suffix}",
        str(input_path),
        f"-o{output_format}",
        "-O",
        str(output_path),
    ]
    logger.debug("Running: %s", " ".join(cmd))
    try:
        completed = subprocess.run(cmd, text=True, capture_output=True, check=False, timeout=600)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f"obabel timed out after 600s: {exc}") from exc
    if completed.returncode != 0:
        details = (completed.stderr or completed.stdout or "").strip()
        raise RuntimeError(f"obabel failed (exit={completed.returncode}): {details}")
    if not output_path.exists():
        raise RuntimeError(f"obabel reported success but did not write: {output_path}")


def _meeko_mol_to_pdbqt(*, mol: Any, output_path: Path) -> None:
    """
    Write a single-molecule PDBQT using Meeko.

    Implemented defensively to tolerate minor API differences across Meeko versions.
    """
    from meeko import MoleculePreparation  # type: ignore[import-not-found]

    prep = MoleculePreparation()
    prepared = prep.prepare(mol)
    if isinstance(prepared, list):
        if not prepared:
            raise RuntimeError("Meeko preparation returned an empty list.")
        prepared = prepared[0]

    pdbqt_text: str | None = None
    error_text: str | None = None

    try:
        from meeko import PDBQTWriterLegacy  # type: ignore[import-not-found]

        out = PDBQTWriterLegacy.write_string(prepared)
        if isinstance(out, tuple):
            pdbqt_text = out[0]
            if len(out) >= 3 and not out[1]:
                error_text = str(out[2])
        else:
            pdbqt_text = str(out)
    except Exception:
        pdbqt_text = None

    if pdbqt_text is None:
        try:
            from meeko import PDBQTWriter  # type: ignore[import-not-found]

            out = PDBQTWriter.write_string(prepared)
            pdbqt_text = out[0] if isinstance(out, tuple) else str(out)
        except Exception as exc:
            raise RuntimeError(f"Meeko PDBQT writing failed: {exc}") from exc

    if error_text:
        raise RuntimeError(f"Meeko reported an error: {error_text}")

    output_path.write_text(pdbqt_text)


def _meeko_convert_to_pdbqt(
    *,
    input_path: Path,
    output_path: Path,
    logger: logging.Logger,
) -> None:
    try:
        from rdkit import Chem  # type: ignore[import-not-found]
    except Exception as exc:
        raise RuntimeError("RDKit is required for Meeko-based PDBQT generation.") from exc

    ext = input_path.suffix.lower()
    if ext == ".mol2":
        mol = Chem.MolFromMol2File(str(input_path), sanitize=True, removeHs=False)
    elif ext == ".sdf":
        supplier = Chem.SDMolSupplier(str(input_path), removeHs=False)
        mol = supplier[0] if supplier and len(supplier) else None
    else:
        raise ValueError(f"Unsupported input format '{input_path.suffix}'. Use .sdf or .mol2.")

    if mol is None:
        raise RuntimeError("RDKit could not parse ligand (malformed or empty file).")

    logger.debug("Meeko pathway: RDKit -> Meeko -> PDBQT")
    _meeko_mol_to_pdbqt(mol=mol, output_path=output_path)


def _write_single_mol_sdf(*, mol: Any, output_sdf: Path) -> None:
    from rdkit import Chem  # type: ignore[import-not-found]

    output_sdf.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(output_sdf))
    writer.write(mol)
    writer.close()


def convert_ligand(
    *,
    input_path: Path,
    output_path: Path,
    rdkit_mol: Any | None,
    toolchain: Toolchain,
    logger: logging.Logger,
) -> str:
    """
    Convert one ligand to PDBQT and write to output_path.

    Returns a string describing the pathway used.
    """
    # Preferred: Meeko directly from an RDKit molecule (when provided).
    if rdkit_mol is not None and toolchain.meeko and toolchain.rdkit:
        logger.debug("Option A: RDKit -> Meeko -> PDBQT")
        _meeko_mol_to_pdbqt(mol=rdkit_mol, output_path=output_path)
        return "meeko"

    # Preferred (file-based): obabel -> mol2 -> meeko
    if rdkit_mol is None and toolchain.obabel and toolchain.meeko and toolchain.rdkit:
        tmp_mol2 = output_path.with_suffix(".tmp.mol2")
        try:
            if input_path.suffix.lower() == ".mol2":
                tmp_mol2 = input_path
            else:
                logger.debug("Option A: obabel -> MOL2, then Meeko -> PDBQT")
                _obabel_convert(
                    obabel=toolchain.obabel,
                    input_path=input_path,
                    output_path=tmp_mol2,
                    output_format="mol2",
                    logger=logger,
                )
            _meeko_convert_to_pdbqt(input_path=tmp_mol2, output_path=output_path, logger=logger)
            return "obabel+meeko"
        finally:
            if tmp_mol2 != input_path and tmp_mol2.exists():
                try:
                    tmp_mol2.unlink()
                except Exception:
                    pass

    # If Meeko is available but obabel is not, try a direct Meeko conversion.
    if rdkit_mol is None and toolchain.meeko and toolchain.rdkit:
        logger.debug("Option A (no obabel): Meeko -> PDBQT")
        _meeko_convert_to_pdbqt(input_path=input_path, output_path=output_path, logger=logger)
        return "meeko"

    # Fallback: obabel directly to PDBQT
    if toolchain.obabel:
        logger.debug("Option B: obabel -> PDBQT")
        if rdkit_mol is not None:
            tmp_sdf = output_path.with_suffix(".tmp.sdf")
            try:
                _write_single_mol_sdf(mol=rdkit_mol, output_sdf=tmp_sdf)
                _obabel_convert(
                    obabel=toolchain.obabel,
                    input_path=tmp_sdf,
                    output_path=output_path,
                    output_format="pdbqt",
                    logger=logger,
                )
            finally:
                if tmp_sdf.exists():
                    try:
                        tmp_sdf.unlink()
                    except Exception:
                        pass
        else:
            _obabel_convert(
                obabel=toolchain.obabel,
                input_path=input_path,
                output_path=output_path,
                output_format="pdbqt",
                logger=logger,
            )
        return "obabel"

    raise RuntimeError(
        "No available conversion pathway. Install OpenBabel (obabel) and/or Meeko + RDKit."
    )


def write_manifest(rows: list[dict[str, str]], *, output_dir: Path) -> Path:
    manifest_path = output_dir / "manifest.csv"
    fieldnames = ["ligand_id", "input_path", "output_path", "status", "error", "timestamp"]
    with manifest_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})
    return manifest_path


def _as_relpath(path: Path, *, project_root: Path) -> str:
    try:
        return str(path.resolve().relative_to(project_root.resolve()))
    except Exception:
        return str(path)


def _expand_input_to_records(
    *,
    input_path: Path,
    output_dir: Path,
    toolchain: Toolchain,
    used_ids: set[str],
    project_root: Path,
    logger: logging.Logger,
) -> list[LigandRecord]:
    rel = _as_relpath(input_path, project_root=project_root)

    if input_path.suffix.lower() == ".sdf" and toolchain.rdkit:
        from rdkit import Chem  # type: ignore[import-not-found]

        supplier = Chem.SDMolSupplier(str(input_path), removeHs=False)
        records: list[LigandRecord] = []
        for idx, mol in enumerate(supplier, start=1):
            if mol is None:
                continue
            name = None
            for key in ("CHEMBL_ID", "chembl_id", "_Name", "ID", "Name"):
                if mol.HasProp(key):
                    try:
                        name = mol.GetProp(key)
                        break
                    except Exception:
                        name = None

            base = _sanitize_id(name) if isinstance(name, str) and name.strip() else f"{input_path.stem}_{idx}"
            ligand_id = _safe_ligand_id(base, used=used_ids)
            output_path = output_dir / f"{ligand_id}.pdbqt"
            records.append(
                LigandRecord(
                    ligand_id=ligand_id,
                    input_path=input_path,
                    input_label=f"{rel}#{idx}",
                    output_path=output_path,
                    rdkit_mol=mol,
                )
            )

        if records:
            if len(records) > 1:
                logger.info("Expanded %s -> %d molecule(s)", rel, len(records))
            else:
                logger.debug("Expanded %s -> %d molecule(s)", rel, len(records))
        return records

    ligand_id = _safe_ligand_id(_sanitize_id(input_path.stem), used=used_ids)
    output_path = output_dir / f"{ligand_id}.pdbqt"
    return [
        LigandRecord(
            ligand_id=ligand_id,
            input_path=input_path,
            input_label=rel,
            output_path=output_path,
            rdkit_mol=None,
        )
    ]


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Prepare ligands for docking (SDF/MOL2 -> PDBQT) with a manifest.")
    parser.add_argument("--input-dir", type=Path, default=Path("data/ligands_sdf"), help="Directory of input ligands.")
    parser.add_argument("--output-dir", type=Path, default=Path("data/ligands_pdbqt"), help="Directory for PDBQT outputs.")
    parser.add_argument("--pattern", type=str, default="*.sdf", help="Glob pattern for inputs (e.g. '*.sdf' or '*.mol2').")
    parser.add_argument("--max-ligands", type=int, default=None, help="Process only the first N ligands (sorted).")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite existing output PDBQT files.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]
    input_dir = (project_root / args.input_dir).resolve() if not args.input_dir.is_absolute() else args.input_dir.resolve()
    output_dir = (project_root / args.output_dir).resolve() if not args.output_dir.is_absolute() else args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    toolchain = _detect_toolchain()
    logger.info("Toolchain: obabel=%s, meeko=%s, rdkit=%s", toolchain.obabel or "missing", toolchain.meeko, toolchain.rdkit)
    if not toolchain.obabel and not (toolchain.meeko and toolchain.rdkit):
        logger.error("No usable toolchain found. Install OpenBabel (obabel) and/or Meeko + RDKit.")
        manifest_path = write_manifest([], output_dir=output_dir)
        logger.info("Wrote manifest: %s", manifest_path)
        return 2

    if not input_dir.exists() or not input_dir.is_dir():
        logger.error("Input directory does not exist or is not a directory: %s", input_dir)
        manifest_path = write_manifest([], output_dir=output_dir)
        logger.info("Wrote manifest: %s", manifest_path)
        return 2

    inputs = _find_inputs(input_dir, args.pattern)
    if not inputs:
        logger.error("No input ligands matched %s in %s", args.pattern, input_dir)
        manifest_path = write_manifest([], output_dir=output_dir)
        logger.info("Wrote manifest: %s", manifest_path)
        return 2

    used_ids: set[str] = set()
    rows: list[dict[str, str]] = []
    success = 0
    failed = 0
    skipped = 0

    records: list[LigandRecord] = []
    for input_path in inputs:
        try:
            expanded = _expand_input_to_records(
                input_path=input_path,
                output_dir=output_dir,
                toolchain=toolchain,
                used_ids=used_ids,
                project_root=project_root,
                logger=logger,
            )
            if not expanded:
                failed += 1
                msg = "No molecules found (empty or malformed input)."
                logger.error("FAIL %s: %s", _as_relpath(input_path, project_root=project_root), msg)
                rows.append(
                    {
                        "ligand_id": _sanitize_id(input_path.stem),
                        "input_path": _as_relpath(input_path, project_root=project_root),
                        "output_path": "",
                        "status": "fail",
                        "error": msg,
                        "timestamp": _utc_timestamp(),
                    }
                )
            else:
                records.extend(expanded)
        except Exception as exc:
            failed += 1
            msg = str(exc).strip()
            logger.error("FAIL %s: %s", _as_relpath(input_path, project_root=project_root), msg)
            rows.append(
                {
                    "ligand_id": _sanitize_id(input_path.stem),
                    "input_path": _as_relpath(input_path, project_root=project_root),
                    "output_path": "",
                    "status": "fail",
                    "error": msg,
                    "timestamp": _utc_timestamp(),
                }
            )

    if args.max_ligands is not None:
        if args.max_ligands <= 0:
            logger.error("--max-ligands must be a positive integer.")
            return 2
        records = records[: args.max_ligands]

    logger.info("Found %d ligand record(s) to process.", len(records))

    for rec in records:
        ligand_id = rec.ligand_id
        input_label = rec.input_label
        output_path = rec.output_path
        ts = _utc_timestamp()

        if output_path.exists() and not args.overwrite:
            skipped += 1
            logger.info("SKIP %s (exists): %s", ligand_id, output_path)
            rows.append(
                {
                    "ligand_id": ligand_id,
                    "input_path": input_label,
                    "output_path": _as_relpath(output_path, project_root=project_root),
                    "status": "skipped",
                    "error": "",
                    "timestamp": ts,
                }
            )
            continue

        if output_path.exists() and args.overwrite:
            try:
                output_path.unlink()
            except Exception:
                pass

        try:
            pathway = convert_ligand(
                input_path=rec.input_path,
                output_path=output_path,
                rdkit_mol=rec.rdkit_mol,
                toolchain=toolchain,
                logger=logger,
            )
            success += 1
            logger.info("OK   %s (%s) -> %s", ligand_id, pathway, output_path)
            rows.append(
                {
                    "ligand_id": ligand_id,
                    "input_path": input_label,
                    "output_path": _as_relpath(output_path, project_root=project_root),
                    "status": "success",
                    "error": "",
                    "timestamp": ts,
                }
            )
        except Exception as exc:
            failed += 1
            msg = str(exc).strip()
            logger.error("FAIL %s: %s", ligand_id, msg)
            rows.append(
                {
                    "ligand_id": ligand_id,
                    "input_path": input_label,
                    "output_path": _as_relpath(output_path, project_root=project_root),
                    "status": "fail",
                    "error": msg,
                    "timestamp": ts,
                }
            )

    manifest_path = write_manifest(rows, output_dir=output_dir)
    logger.info("Wrote manifest: %s", manifest_path)
    logger.info("Summary: %d success, %d fail, %d skipped", success, failed, skipped)
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
