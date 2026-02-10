#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import logging
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from time import perf_counter

import yaml


@dataclass(frozen=True)
class VinaSettings:
    executable: str
    exhaustiveness: int
    num_modes: int
    energy_range: int


@dataclass(frozen=True)
class VinaExecutableInfo:
    path: str
    supports_log: bool


@dataclass(frozen=True)
class ReceptorSettings:
    path: Path


@dataclass(frozen=True)
class GridSettings:
    center: tuple[float, float, float]
    size: tuple[float, float, float]


@dataclass(frozen=True)
class LigandSettings:
    input_dir: Path
    pattern: str


@dataclass(frozen=True)
class OutputSettings:
    run_dir: Path
    results_csv: Path
    log_file: Path
    keep_top_n: int | None


@dataclass(frozen=True)
class DockingConfig:
    config_path: Path
    project_root: Path
    vina: VinaSettings
    receptor: ReceptorSettings
    grid: GridSettings
    ligands: LigandSettings
    output: OutputSettings


def _require(mapping: dict[str, Any], key: str, *, ctx: str) -> Any:
    if key not in mapping:
        raise KeyError(f"Missing required key '{key}' in {ctx}")
    return mapping[key]


def _resolve_under_root(project_root: Path, maybe_relative: Path) -> Path:
    if maybe_relative.is_absolute():
        return maybe_relative
    return (project_root / maybe_relative).resolve()


def _ensure_under_root(project_root: Path, path: Path, *, what: str) -> None:
    project_root_resolved = project_root.resolve()
    path_resolved = path.resolve()
    try:
        path_resolved.relative_to(project_root_resolved)
    except ValueError as exc:
        raise ValueError(f"{what} must be under the project root ({project_root_resolved}): {path_resolved}") from exc


def _parse_vec3(value: Any, *, ctx: str) -> tuple[float, float, float]:
    if not isinstance(value, list) or len(value) != 3:
        raise ValueError(f"{ctx} must be a list of length 3.")
    return (float(value[0]), float(value[1]), float(value[2]))


def load_config(config_path: Path, *, project_root: Path) -> DockingConfig:
    if not config_path.exists():
        raise FileNotFoundError(f"Config file does not exist: {config_path}")

    raw = yaml.safe_load(config_path.read_text())
    if not isinstance(raw, dict):
        raise ValueError("Config must be a YAML mapping at the top level.")

    vina_raw = _require(raw, "vina", ctx="top-level")
    receptor_raw = _require(raw, "receptor", ctx="top-level")
    grid_raw = _require(raw, "grid", ctx="top-level")
    ligands_raw = _require(raw, "ligands", ctx="top-level")
    output_raw = _require(raw, "output", ctx="top-level")

    if not all(isinstance(x, dict) for x in (vina_raw, receptor_raw, grid_raw, ligands_raw, output_raw)):
        raise ValueError("Config sections vina/receptor/grid/ligands/output must be mappings.")

    vina = VinaSettings(
        executable=str(vina_raw.get("executable", "vina")),
        exhaustiveness=int(vina_raw.get("exhaustiveness", 8)),
        num_modes=int(vina_raw.get("num_modes", 9)),
        energy_range=int(vina_raw.get("energy_range", 3)),
    )

    receptor_path = _resolve_under_root(project_root, Path(str(_require(receptor_raw, "path", ctx="receptor"))))
    receptor = ReceptorSettings(path=receptor_path)

    grid = GridSettings(
        center=_parse_vec3(_require(grid_raw, "center", ctx="grid"), ctx="grid.center"),
        size=_parse_vec3(_require(grid_raw, "size", ctx="grid"), ctx="grid.size"),
    )

    lig_input_dir = _resolve_under_root(project_root, Path(str(_require(ligands_raw, "input_dir", ctx="ligands"))))
    ligands = LigandSettings(
        input_dir=lig_input_dir,
        pattern=str(_require(ligands_raw, "pattern", ctx="ligands")),
    )

    run_dir = _resolve_under_root(project_root, Path(str(_require(output_raw, "run_dir", ctx="output"))))
    _ensure_under_root(project_root, run_dir, what="output.run_dir")

    results_csv_rel = Path(str(_require(output_raw, "results_csv", ctx="output")))
    log_file_rel = Path(str(_require(output_raw, "log_file", ctx="output")))
    if results_csv_rel.is_absolute() or log_file_rel.is_absolute():
        raise ValueError("output.results_csv and output.log_file must be relative paths (within output.run_dir).")

    keep_top_n_val = output_raw.get("keep_top_n", None)
    keep_top_n: int | None
    if keep_top_n_val in (None, "null"):
        keep_top_n = None
    else:
        keep_top_n = int(keep_top_n_val)
        if keep_top_n <= 0:
            raise ValueError("output.keep_top_n must be a positive integer or null.")

    output = OutputSettings(
        run_dir=run_dir,
        results_csv=(run_dir / results_csv_rel),
        log_file=(run_dir / log_file_rel),
        keep_top_n=keep_top_n,
    )

    return DockingConfig(
        config_path=config_path.resolve(),
        project_root=project_root.resolve(),
        vina=vina,
        receptor=receptor,
        grid=grid,
        ligands=ligands,
        output=output,
    )


def validate_config(cfg: DockingConfig) -> VinaExecutableInfo:
    if not cfg.receptor.path.exists():
        raise FileNotFoundError(f"Receptor file does not exist: {cfg.receptor.path}")
    if not cfg.ligands.input_dir.exists():
        raise FileNotFoundError(f"Ligand input directory does not exist: {cfg.ligands.input_dir}")
    if not cfg.ligands.input_dir.is_dir():
        raise NotADirectoryError(f"Ligand input_dir is not a directory: {cfg.ligands.input_dir}")

    exe = cfg.vina.executable
    if os.sep in exe or (os.altsep and os.altsep in exe):
        exe_path = _resolve_under_root(cfg.project_root, Path(exe))
        if not exe_path.exists():
            raise FileNotFoundError(f"Vina executable not found at path: {exe_path}")
        vina_path = str(exe_path)
    else:
        resolved = shutil.which(exe)
        if not resolved:
            raise FileNotFoundError(f"Vina executable '{exe}' not found on PATH.")
        vina_path = resolved

    try:
        help_out = subprocess.run(
            [vina_path, "--help"],
            text=True,
            capture_output=True,
            check=False,
            timeout=10,
        )
        supports_log = "--log" in (help_out.stdout or "") or "--log" in (help_out.stderr or "")
    except Exception:
        supports_log = False

    return VinaExecutableInfo(path=vina_path, supports_log=supports_log)


def find_ligands(cfg: DockingConfig) -> list[Path]:
    ligands = sorted(cfg.ligands.input_dir.glob(cfg.ligands.pattern))
    ligands = [p.resolve() for p in ligands if p.is_file()]
    if not ligands:
        raise FileNotFoundError(
            f"No ligands found in {cfg.ligands.input_dir} matching pattern '{cfg.ligands.pattern}'."
        )
    return ligands


def build_vina_command(
    *,
    vina_executable: str,
    receptor: Path,
    ligand: Path,
    grid: GridSettings,
    vina: VinaSettings,
    out_pose: Path,
    out_log: Path,
    supports_log: bool,
) -> list[str]:
    (cx, cy, cz) = grid.center
    (sx, sy, sz) = grid.size
    cmd = [
        vina_executable,
        "--receptor",
        str(receptor),
        "--ligand",
        str(ligand),
        "--center_x",
        str(cx),
        "--center_y",
        str(cy),
        "--center_z",
        str(cz),
        "--size_x",
        str(sx),
        "--size_y",
        str(sy),
        "--size_z",
        str(sz),
        "--exhaustiveness",
        str(vina.exhaustiveness),
        "--num_modes",
        str(vina.num_modes),
        "--energy_range",
        str(vina.energy_range),
        "--out",
        str(out_pose),
    ]
    if supports_log:
        cmd += ["--log", str(out_log)]
    return cmd


def parse_score(vina_log_text: str) -> float:
    """
    Parse the best (lowest) binding energy in kcal/mol from a Vina log.
    Prefers the first entry in the standard results table.
    """
    # Standard table row begins with mode number "1" followed by affinity.
    m = re.search(r"^\s*1\s+(-?\d+(?:\.\d+)?)\s+", vina_log_text, flags=re.MULTILINE)
    if m:
        return float(m.group(1))

    # Fallback patterns sometimes seen in wrappers/logging variants.
    m = re.search(r"Affinity\s*:\s*(-?\d+(?:\.\d+)?)", vina_log_text)
    if m:
        return float(m.group(1))

    raise ValueError("Could not parse docking score from Vina log.")


def run_vina(cmd: list[str], *, logger: logging.Logger) -> subprocess.CompletedProcess[str]:
    logger.debug("Running: %s", " ".join(cmd))
    return subprocess.run(cmd, text=True, capture_output=True, check=False, timeout=600)


def write_results(
    results: list[dict[str, Any]],
    *,
    results_csv_path: Path,
    keep_top_n: int | None,
    logger: logging.Logger,
) -> None:
    results_sorted = sorted(results, key=lambda r: r["score_kcal_mol"])
    for i, row in enumerate(results_sorted, start=1):
        row["rank"] = i

    fieldnames = [
        "ligand_id",
        "score_kcal_mol",
        "rank",
        "pose_path",
        "log_path",
        "runtime_seconds",
        "timestamp",
    ]
    results_csv_path.parent.mkdir(parents=True, exist_ok=True)

    def _write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        with path.open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            for row in rows:
                writer.writerow({k: row.get(k) for k in fieldnames})

    _write_csv(results_csv_path, results_sorted)
    logger.info("Wrote results CSV: %s", results_csv_path)

    if keep_top_n is not None:
        top_path = results_csv_path.parent / f"results_top_{keep_top_n}.csv"
        _write_csv(top_path, results_sorted[:keep_top_n])
        logger.info("Wrote top-%d results CSV: %s", keep_top_n, top_path)


def main(argv: list[str]) -> int:
    project_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(
        description="Config-driven batch docking pipeline for AutoDock Vina (reproducible run directories + CSV results)."
    )
    parser.add_argument("--config", type=Path, default=Path("configs/docking.yaml"), help="Path to YAML config.")
    parser.add_argument("--dry-run", action="store_true", help="Validate + list planned jobs without running Vina.")
    parser.add_argument("--overwrite", action="store_true", help="Allow overwriting an existing output.run_dir.")
    parser.add_argument("--verbose", action="store_true", help="Enable debug-level logging.")
    args = parser.parse_args(argv)

    logger = logging.getLogger("run_vina")
    logger.handlers.clear()
    logger.propagate = False
    logger.setLevel(logging.DEBUG)
    console = logging.StreamHandler()
    console.setLevel(logging.DEBUG if args.verbose else logging.INFO)
    console.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(console)

    try:
        cfg = load_config(args.config, project_root=project_root)
        vina_info = validate_config(cfg)
        ligands = find_ligands(cfg)
    except Exception as exc:
        logger.error("%s", exc)
        return 2

    run_dir = cfg.output.run_dir
    poses_dir = run_dir / "poses"
    logs_dir = run_dir / "logs"
    results_csv_path = cfg.output.results_csv
    docking_log_path = cfg.output.log_file

    if run_dir.exists():
        if args.dry_run:
            logger.info("Run directory already exists: %s", run_dir)
            if args.overwrite:
                logger.info("--overwrite set: would remove and recreate %s", run_dir)
            else:
                logger.info("Without --overwrite, a real run would fail.")
        else:
            if not args.overwrite:
                logger.error("Run directory already exists (use --overwrite to replace): %s", run_dir)
                return 2
            if run_dir.resolve() == cfg.project_root.resolve() or run_dir.resolve() == Path("/"):
                logger.error("Refusing to overwrite unsafe run_dir: %s", run_dir)
                return 2
            shutil.rmtree(run_dir)

    if args.dry_run:
        logger.info("Config: %s", cfg.config_path)
        logger.info("Vina executable: %s", vina_info.path)
        logger.info("Vina supports --log: %s", vina_info.supports_log)
        logger.info("Receptor: %s", cfg.receptor.path)
        logger.info("Ligands: %d matched in %s (%s)", len(ligands), cfg.ligands.input_dir, cfg.ligands.pattern)
        logger.info("Planned outputs:")
        logger.info("  run_dir: %s", run_dir)
        logger.info("  poses/: %s", poses_dir)
        logger.info("  logs/: %s", logs_dir)
        logger.info("  results CSV: %s", results_csv_path)
        logger.info("  docking log: %s", docking_log_path)
        for ligand in ligands:
            ligand_id = ligand.stem
            pose_path = poses_dir / f"{ligand_id}.pdbqt"
            log_path = logs_dir / f"{ligand_id}.txt"
            cmd = build_vina_command(
                vina_executable=vina_info.path,
                receptor=cfg.receptor.path,
                ligand=ligand,
                grid=cfg.grid,
                vina=cfg.vina,
                out_pose=pose_path,
                out_log=log_path,
                supports_log=vina_info.supports_log,
            )
            logger.info("JOB %s", ligand_id)
            logger.info("  pose: %s", pose_path)
            logger.info("  log : %s", log_path)
            logger.info("  cmd : %s", " ".join(cmd))
        return 0

    run_dir.mkdir(parents=True, exist_ok=True)
    poses_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    docking_log_path.parent.mkdir(parents=True, exist_ok=True)
    file_handler = logging.FileHandler(docking_log_path)
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(logging.Formatter("%(asctime)s | %(levelname)s | %(message)s"))
    logger.addHandler(file_handler)

    shutil.copy2(cfg.config_path, run_dir / "config.used.yaml")

    start_ts = datetime.now(tz=timezone.utc)
    logger.info("Start time (UTC): %s", start_ts.isoformat(timespec="seconds"))
    logger.info("Config used: %s", cfg.config_path)
    logger.info("Run dir: %s", run_dir)
    logger.info("Number of ligands: %d", len(ligands))

    total_start = perf_counter()
    results: list[dict[str, Any]] = []
    failures = 0

    for ligand in ligands:
        ligand_id = ligand.stem
        pose_path = poses_dir / f"{ligand_id}.pdbqt"
        log_path = logs_dir / f"{ligand_id}.txt"

        cmd = build_vina_command(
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
            completed = run_vina(cmd, logger=logger)
            runtime_s = perf_counter() - ligand_start
        except subprocess.TimeoutExpired as exc:
            runtime_s = perf_counter() - ligand_start
            failures += 1
            logger.error("TIMEOUT %s (%.2fs)", ligand_id, runtime_s)
            if getattr(exc, "stdout", None):
                logger.debug("stdout (%s):\n%s", ligand_id, str(exc.stdout).rstrip())
            if getattr(exc, "stderr", None):
                logger.debug("stderr (%s):\n%s", ligand_id, str(exc.stderr).rstrip())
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
                logger.error("FAIL %s: Vina did not write expected log file: %s", ligand_id, log_path)
                continue
        else:
            log_path.write_text((completed.stdout or "") + ("\n" if completed.stdout else "") + (completed.stderr or ""))
        if not pose_path.exists():
            failures += 1
            logger.error("FAIL %s: Vina did not write expected pose file: %s", ligand_id, pose_path)
            continue

        try:
            score = parse_score(log_path.read_text(errors="replace"))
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
            write_results(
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
