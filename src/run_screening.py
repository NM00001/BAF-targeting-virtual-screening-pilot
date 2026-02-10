#!/usr/bin/env python3
from __future__ import annotations

import argparse
import logging
import shutil
import sys
from pathlib import Path
from datetime import datetime, timezone
from time import perf_counter
from typing import Any

import yaml

import run_vina


def _setup_logger(*, verbose: bool) -> logging.Logger:
    logger = logging.getLogger("run_screening")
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


def _safe_rmtree(path: Path) -> None:
    root = Path(__file__).resolve().parents[1].resolve()
    resolved = path.resolve()
    if resolved == root or resolved == Path("/"):
        raise ValueError(f"Refusing to delete unsafe path: {resolved}")
    try:
        resolved.relative_to(root)
    except ValueError as exc:
        raise ValueError(f"Refusing to delete path outside project root: {resolved}") from exc
    shutil.rmtree(resolved)


def _write_config_for_screening(
    *,
    base_config_path: Path,
    output_dir: Path,
    ligands_dir: Path,
    logger: logging.Logger,
) -> Path:
    raw = yaml.safe_load(base_config_path.read_text())
    if not isinstance(raw, dict):
        raise ValueError("Base config must be a YAML mapping.")

    raw.setdefault("ligands", {})
    if not isinstance(raw["ligands"], dict):
        raise ValueError("Config.ligands must be a mapping.")
    raw["ligands"]["input_dir"] = str(ligands_dir)
    raw["ligands"]["pattern"] = "*.pdbqt"

    raw.setdefault("output", {})
    if not isinstance(raw["output"], dict):
        raise ValueError("Config.output must be a mapping.")
    raw["output"]["run_dir"] = str(output_dir)
    raw["output"].setdefault("results_csv", "results.csv")
    raw["output"].setdefault("log_file", "docking.log")
    raw["output"].setdefault("keep_top_n", 20)

    config_path = output_dir / "config.screening.yaml"
    config_path.parent.mkdir(parents=True, exist_ok=True)
    config_path.write_text(yaml.safe_dump(raw, sort_keys=False))
    logger.info("Wrote screening config: %s", config_path)
    return config_path


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Run a screening campaign using prepared ligands + AutoDock Vina.")
    parser.add_argument("--config", type=Path, default=Path("configs/docking.yaml"), help="Base docking config.")
    parser.add_argument("--max-ligands", type=int, default=1000, help="Limit number of ligands docked.")
    parser.add_argument("--output-dir", type=Path, default=None, help="Output run folder (overrides config output.run_dir).")
    parser.add_argument("--overwrite", action="store_true", help="Overwrite output-dir if it exists.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = _setup_logger(verbose=args.verbose)
    project_root = Path(__file__).resolve().parents[1]

    base_config_path = _resolve(project_root, args.config)
    ligands_dir = _resolve(project_root, Path("data/ligands_pdbqt"))

    if not base_config_path.exists():
        logger.error("Config file not found: %s", base_config_path)
        return 2
    if args.max_ligands <= 0:
        logger.error("--max-ligands must be a positive integer.")
        return 2
    if not ligands_dir.exists() or not ligands_dir.is_dir():
        logger.error("Prepared ligand directory not found: %s", ligands_dir)
        return 2

    if args.output_dir is not None:
        output_dir = _resolve(project_root, args.output_dir)
    else:
        try:
            base_raw = yaml.safe_load(base_config_path.read_text())
        except Exception as exc:
            logger.error("Failed to read base config YAML: %s", exc)
            return 2
        run_dir = None
        if isinstance(base_raw, dict):
            out = base_raw.get("output")
            if isinstance(out, dict):
                run_dir = out.get("run_dir")
        output_dir = _resolve(project_root, Path(str(run_dir))) if run_dir else _resolve(project_root, Path("runs/chembl_screen"))

    if output_dir.exists():
        if not args.overwrite:
            logger.error("Output directory exists (use --overwrite): %s", output_dir)
            return 2
        _safe_rmtree(output_dir)

    output_dir.mkdir(parents=True, exist_ok=True)

    try:
        screening_config = _write_config_for_screening(
            base_config_path=base_config_path,
            output_dir=output_dir,
            ligands_dir=ligands_dir,
            logger=logger,
        )
    except Exception as exc:
        logger.error("%s", exc)
        return 2

    # Reuse run_vina internals for consistent behavior; just limit ligands here.
    try:
        cfg = run_vina.load_config(screening_config, project_root=project_root)
        vina_info = run_vina.validate_config(cfg)
        ligands = run_vina.find_ligands(cfg)[: args.max_ligands]
    except Exception as exc:
        logger.error("%s", exc)
        return 2

    logger.info("Vina: %s (supports --log: %s)", vina_info.path, vina_info.supports_log)
    logger.info("Receptor: %s", cfg.receptor.path)
    logger.info("Ligands: %d (max=%d)", len(ligands), args.max_ligands)
    logger.info("Run dir: %s", cfg.output.run_dir)

    run_dir = cfg.output.run_dir
    poses_dir = run_dir / "poses"
    logs_dir = run_dir / "logs"
    results_csv_path = cfg.output.results_csv
    docking_log_path = cfg.output.log_file

    run_dir.mkdir(parents=True, exist_ok=True)
    poses_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    docking_log_path.parent.mkdir(parents=True, exist_ok=True)
    file_handler = logging.FileHandler(docking_log_path)
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(file_handler)

    shutil.copy2(screening_config, run_dir / "config.used.yaml")

    start_ts = datetime.now(tz=timezone.utc)
    logger.info("Start time (UTC): %s", start_ts.isoformat(timespec="seconds"))
    logger.info("Config used: %s", screening_config)
    logger.info("Number of ligands: %d", len(ligands))

    total_start = perf_counter()
    results: list[dict[str, Any]] = []
    failures = 0

    for ligand in ligands:
        ligand_id = ligand.stem
        pose_path = poses_dir / f"{ligand_id}.pdbqt"
        log_path = logs_dir / f"{ligand_id}.txt"

        cmd = run_vina.build_vina_command(
            vina_executable=vina_info.path,
            receptor=cfg.receptor.path,
            ligand=ligand,
            grid=cfg.grid,
            vina=cfg.vina,
            out_pose=pose_path,
            out_log=log_path,
            supports_log=vina_info.supports_log,
        )

        ligand_start = perf_counter()
        try:
            completed = run_vina.run_vina(cmd, logger=logger)
            runtime_s = perf_counter() - ligand_start
        except Exception as exc:
            runtime_s = perf_counter() - ligand_start
            failures += 1
            logger.error("FAIL %s: %s (%.2fs)", ligand_id, exc, runtime_s)
            continue

        if completed.returncode != 0:
            failures += 1
            logger.error("FAIL %s (exit=%d, %.2fs)", ligand_id, completed.returncode, runtime_s)
            if completed.stdout.strip():
                logger.debug("stdout (%s):\n%s", ligand_id, completed.stdout.rstrip())
            if completed.stderr.strip():
                logger.debug("stderr (%s):\n%s", ligand_id, completed.stderr.rstrip())
            if not vina_info.supports_log:
                log_path.write_text((completed.stdout or "") + ("\n" if completed.stdout else "") + (completed.stderr or ""))
            continue

        if vina_info.supports_log:
            if not log_path.exists():
                failures += 1
                logger.error("FAIL %s: missing log: %s", ligand_id, log_path)
                continue
        else:
            log_path.write_text((completed.stdout or "") + ("\n" if completed.stdout else "") + (completed.stderr or ""))

        if not pose_path.exists():
            failures += 1
            logger.error("FAIL %s: missing pose: %s", ligand_id, pose_path)
            continue

        try:
            score = run_vina.parse_score(log_path.read_text(errors="replace"))
        except Exception as exc:
            failures += 1
            logger.error("FAIL %s: could not parse score (%s)", ligand_id, exc)
            continue

        ts = datetime.now(tz=timezone.utc).isoformat(timespec="seconds")
        results.append(
            {
                "ligand_id": ligand_id,
                "score_kcal_mol": score,
                "rank": None,
                "pose_path": str(pose_path.relative_to(run_dir)),
                "log_path": str(log_path.relative_to(run_dir)),
                "runtime_seconds": round(runtime_s, 6),
                "timestamp": ts,
            }
        )
        logger.info("OK   %s score=%.3f kcal/mol (%.2fs)", ligand_id, score, runtime_s)

    total_runtime_s = perf_counter() - total_start
    logger.info("Total runtime: %.2f seconds", total_runtime_s)

    if results:
        try:
            run_vina.write_results(
                results,
                results_csv_path=results_csv_path,
                keep_top_n=cfg.output.keep_top_n,
                logger=logger,
            )
        except Exception as exc:
            logger.error("Failed to write results CSV: %s", exc)
            return 1
    else:
        logger.error("No successful dockings; results CSV not written.")

    if failures:
        logger.error("Completed with %d failure(s). See %s for partial outputs.", failures, run_dir)
        return 1

    logger.info("Completed docking for %d ligand(s). Outputs in %s", len(ligands), run_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
