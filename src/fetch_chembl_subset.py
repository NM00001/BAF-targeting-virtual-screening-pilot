#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import logging
import random
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class ChemblRecord:
    chembl_id: str
    smiles: str
    mw: float | None
    logp: float | None
    source_url: str


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("fetch_chembl_subset")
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


def _as_float(value: Any) -> float | None:
    if value is None:
        return None
    try:
        return float(value)
    except Exception:
        return None


def _request_json(
    url: str,
    *,
    params: dict[str, Any] | None,
    logger: logging.Logger,
    timeout_s: int = 30,
    retries: int = 5,
) -> dict[str, Any]:
    qs = urllib.parse.urlencode({k: v for k, v in (params or {}).items() if v is not None})
    full_url = url if not qs else f"{url}?{qs}"

    backoff_s = 1.0
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                full_url,
                headers={
                    "User-Agent": "baf-docking-pilot/1.0 (+https://github.com/)",
                    "Accept": "application/json",
                },
            )
            with urllib.request.urlopen(req, timeout=timeout_s) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
            data = json.loads(raw)
            if not isinstance(data, dict):
                raise ValueError("Expected a JSON object.")
            return data
        except urllib.error.HTTPError as exc:
            last_err = exc
            status = exc.code
            # Retry on transient/server-side issues.
            if status in {429, 500, 502, 503, 504} and attempt < retries:
                logger.warning("HTTP %d on %s (attempt %d/%d); retrying in %.1fs", status, full_url, attempt, retries, backoff_s)
                time.sleep(backoff_s)
                backoff_s = min(backoff_s * 2, 30.0)
                continue
            raise RuntimeError(f"HTTP error {status} for {full_url}: {exc.reason}") from exc
        except urllib.error.URLError as exc:
            last_err = exc
            if attempt < retries:
                logger.warning("Network error on %s (attempt %d/%d): %s; retrying in %.1fs", full_url, attempt, retries, exc.reason, backoff_s)
                time.sleep(backoff_s)
                backoff_s = min(backoff_s * 2, 30.0)
                continue
            raise RuntimeError(f"Network error for {full_url}: {exc.reason}") from exc
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                logger.warning("Error on %s (attempt %d/%d): %s; retrying in %.1fs", full_url, attempt, retries, exc, backoff_s)
                time.sleep(backoff_s)
                backoff_s = min(backoff_s * 2, 30.0)
                continue
            raise

    raise RuntimeError(f"Failed to fetch JSON after {retries} attempts: {full_url}. Last error: {last_err}")


def _extract_records(payload: dict[str, Any], *, logger: logging.Logger) -> list[dict[str, Any]]:
    # ChEMBL API typically returns {"molecules": [...], "page_meta": {...}}
    for key in ("molecules", "molecule", "objects", "results"):
        value = payload.get(key)
        if isinstance(value, list):
            return value
    logger.debug("Unexpected payload keys: %s", sorted(payload.keys()))
    return []


def _next_page(payload: dict[str, Any]) -> str | None:
    page_meta = payload.get("page_meta")
    if isinstance(page_meta, dict):
        nxt = page_meta.get("next")
        if isinstance(nxt, str) and nxt.strip():
            return nxt
    return None


def _normalize_next_url(next_url: str) -> str:
    nxt = next_url.strip()
    if nxt.startswith("http://") or nxt.startswith("https://"):
        return nxt
    if nxt.startswith("/"):
        return urllib.parse.urljoin("https://www.ebi.ac.uk", nxt)
    return urllib.parse.urljoin("https://www.ebi.ac.uk/chembl/api/data/", nxt)


def _chembl_to_record(m: dict[str, Any]) -> ChemblRecord | None:
    chembl_id = m.get("molecule_chembl_id") or m.get("chembl_id") or m.get("molecule_id")
    if not isinstance(chembl_id, str) or not chembl_id.strip():
        return None
    chembl_id = chembl_id.strip()

    structures = m.get("molecule_structures") if isinstance(m.get("molecule_structures"), dict) else {}
    smiles = None
    if isinstance(structures, dict):
        smiles = structures.get("canonical_smiles") or structures.get("standardized_smiles")
    if not isinstance(smiles, str) or not smiles.strip():
        return None
    smiles = smiles.strip()

    props = m.get("molecule_properties") if isinstance(m.get("molecule_properties"), dict) else {}
    mw = _as_float(props.get("full_mwt")) if isinstance(props, dict) else None
    logp = _as_float(props.get("alogp")) if isinstance(props, dict) else None

    source_url = m.get("molecule_url")
    if not isinstance(source_url, str) or not source_url.strip():
        source_url = f"https://www.ebi.ac.uk/chembl/api/data/molecule/{chembl_id}.json"

    return ChemblRecord(chembl_id=chembl_id, smiles=smiles, mw=mw, logp=logp, source_url=source_url)


def fetch_candidates(
    *,
    mw_min: float,
    mw_max: float,
    logp_max: float,
    target_pool: int,
    logger: logging.Logger,
) -> list[ChemblRecord]:
    base = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
    params: dict[str, Any] = {"format": "json", "limit": 100, "offset": 0}

    candidates: list[ChemblRecord] = []
    seen: set[str] = set()
    url: str | None = base
    pages = 0

    while url and pages < 200 and len(candidates) < target_pool:
        pages += 1
        payload = _request_json(url, params=params if url == base else None, logger=logger)
        records = _extract_records(payload, logger=logger)
        if not records:
            break

        for m in records:
            if not isinstance(m, dict):
                continue
            rec = _chembl_to_record(m)
            if rec is None:
                continue
            if rec.chembl_id in seen:
                continue
            if rec.mw is None:
                continue
            if not (mw_min <= rec.mw <= mw_max):
                continue
            if rec.logp is not None and rec.logp > logp_max:
                continue
            # Drug-likeness when available: prefer Rule-of-5 compliant molecules.
            props = m.get("molecule_properties") if isinstance(m.get("molecule_properties"), dict) else {}
            if isinstance(props, dict):
                ro5 = props.get("num_ro5_violations", props.get("ro5_violations"))
                try:
                    if ro5 is not None and int(ro5) > 1:
                        continue
                except Exception:
                    pass
            seen.add(rec.chembl_id)
            candidates.append(rec)

        nxt = _next_page(payload)
        if nxt:
            url = _normalize_next_url(nxt)
            params = {}
        else:
            meta = payload.get("page_meta")
            if isinstance(meta, dict) and isinstance(meta.get("offset"), int) and isinstance(meta.get("limit"), int):
                params = {"format": "json", "limit": int(meta["limit"]), "offset": int(meta["offset"]) + int(meta["limit"])}
                url = base
            else:
                break

    if not candidates:
        raise RuntimeError("No candidates fetched from ChEMBL after filtering. Check network access and filters.")
    return candidates


def write_metadata_csv(records: list[ChemblRecord], *, csv_path: Path) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["chembl_id", "smiles", "mw", "logp", "source_url"]
    with csv_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in records:
            writer.writerow(
                {
                    "chembl_id": r.chembl_id,
                    "smiles": r.smiles,
                    "mw": "" if r.mw is None else f"{r.mw:.3f}",
                    "logp": "" if r.logp is None else f"{r.logp:.3f}",
                    "source_url": r.source_url,
                }
            )


def _try_write_sdf(records: list[ChemblRecord], *, sdf_path: Path, rng: random.Random, logger: logging.Logger) -> bool:
    try:
        from rdkit import Chem  # type: ignore[import-not-found]
        from rdkit.Chem import AllChem  # type: ignore[import-not-found]
    except Exception:
        return False

    sdf_path.parent.mkdir(parents=True, exist_ok=True)
    writer = Chem.SDWriter(str(sdf_path))
    written = 0
    for r in records:
        mol = Chem.MolFromSmiles(r.smiles)
        if mol is None:
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3() if hasattr(AllChem, "ETKDGv3") else AllChem.ETKDG()
        params.randomSeed = int(rng.random() * 2**31)
        try:
            code = AllChem.EmbedMolecule(mol, params)
            if code != 0:
                code = AllChem.EmbedMolecule(mol, randomSeed=int(rng.random() * 2**31), useRandomCoords=True)
            if code == 0:
                try:
                    AllChem.UFFOptimizeMolecule(mol, maxIters=200)
                except Exception:
                    pass
        except Exception:
            pass
        if mol.GetNumConformers() == 0:
            try:
                AllChem.Compute2DCoords(mol)
            except Exception:
                pass

        mol.SetProp("_Name", r.chembl_id)
        mol.SetProp("CHEMBL_ID", r.chembl_id)
        mol.SetProp("SMILES", r.smiles)
        if r.mw is not None:
            mol.SetProp("MW", f"{r.mw:.3f}")
        if r.logp is not None:
            mol.SetProp("LOGP", f"{r.logp:.3f}")
        mol.SetProp("SOURCE_URL", r.source_url)
        writer.write(mol)
        written += 1

    writer.close()
    if written == 0:
        raise RuntimeError("RDKit was available but wrote 0 molecules to SDF (SMILES parsing may have failed).")
    logger.info("Wrote SDF (%d molecules): %s", written, sdf_path)
    return True


def _write_smiles_fallback(records: list[ChemblRecord], *, smiles_path: Path, logger: logging.Logger) -> None:
    smiles_path.parent.mkdir(parents=True, exist_ok=True)
    with smiles_path.open("w") as f:
        for r in records:
            f.write(f"{r.smiles}\t{r.chembl_id}\n")
    logger.warning("RDKit not available; wrote SMILES instead of SDF: %s", smiles_path)


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Download a reproducible drug-like subset from ChEMBL and write SDF+CSV.")
    parser.add_argument("--output", type=Path, default=Path("data/chembl/chembl_subset.sdf"), help="Output SDF path.")
    parser.add_argument("--max-molecules", type=int, default=200, help="Number of molecules to select.")
    parser.add_argument("--mw-min", type=float, default=200.0, help="Minimum molecular weight.")
    parser.add_argument("--mw-max", type=float, default=500.0, help="Maximum molecular weight.")
    parser.add_argument("--logp-max", type=float, default=5.0, help="Maximum ALogP (when available).")
    parser.add_argument("--random-seed", type=int, default=42, help="Random seed for reproducible selection.")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite outputs if they exist.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    if args.max_molecules <= 0:
        logger.error("--max-molecules must be a positive integer.")
        return 2
    if args.mw_min <= 0 or args.mw_max <= 0 or args.mw_min > args.mw_max:
        logger.error("Invalid MW bounds: mw-min must be >0 and <= mw-max.")
        return 2

    output_sdf = _resolve_path(project_root, args.output)
    output_csv = output_sdf.with_suffix(".csv")
    output_smi = output_sdf.with_suffix(".smi")

    for p in (output_sdf, output_csv, output_smi):
        if p.exists() and not args.overwrite:
            logger.error("Output already exists (use --overwrite): %s", p)
            return 2
        if p.exists() and args.overwrite:
            try:
                p.unlink()
            except Exception:
                pass

    rng = random.Random(args.random_seed)

    target_pool = max(args.max_molecules * 3, args.max_molecules + 50)
    try:
        candidates = fetch_candidates(
            mw_min=float(args.mw_min),
            mw_max=float(args.mw_max),
            logp_max=float(args.logp_max),
            target_pool=target_pool,
            logger=logger,
        )
    except Exception as exc:
        logger.error("%s", exc)
        return 1

    candidates = sorted(candidates, key=lambda r: r.chembl_id)
    rng.shuffle(candidates)
    selected = candidates[: args.max_molecules]
    if len(selected) < args.max_molecules:
        logger.warning("Only %d molecules available after filtering; requested %d.", len(selected), args.max_molecules)

    write_metadata_csv(selected, csv_path=output_csv)
    logger.info("Wrote metadata CSV: %s", output_csv)

    mws = [r.mw for r in selected if r.mw is not None]
    if mws:
        logger.info("MW range: %.1f–%.1f", min(mws), max(mws))

    logps = [r.logp for r in selected if r.logp is not None]
    if logps:
        logger.info("LogP range: %.2f–%.2f", min(logps), max(logps))

    ok_sdf = False
    try:
        ok_sdf = _try_write_sdf(selected, sdf_path=output_sdf, rng=rng, logger=logger)
    except Exception as exc:
        logger.warning("Failed to write SDF via RDKit: %s", exc)
        ok_sdf = False

    if not ok_sdf:
        _write_smiles_fallback(selected, smiles_path=output_smi, logger=logger)

    logger.info("Fetched candidates: %d | Selected: %d", len(candidates), len(selected))
    logger.info("Output dir: %s", output_sdf.parent)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
