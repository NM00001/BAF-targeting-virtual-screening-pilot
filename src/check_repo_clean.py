#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class FileInfo:
    path: Path
    size_bytes: int
    tracked: bool
    ignored: bool


def _repo_root() -> Path:
    return Path(__file__).resolve().parents[1]


def _walk_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for p in root.rglob("*"):
        if p.is_dir():
            continue
        if ".git" in p.parts:
            continue
        files.append(p)
    return files


def _human_bytes(n: int) -> str:
    units = ["B", "KB", "MB", "GB"]
    v = float(n)
    for u in units:
        if v < 1024 or u == units[-1]:
            return f"{v:.1f} {u}" if u != "B" else f"{int(v)} {u}"
        v /= 1024.0
    return f"{n} B"


def _git_ls_files(root: Path) -> set[Path]:
    try:
        out = subprocess.run(
            ["git", "ls-files", "-z"],
            cwd=str(root),
            text=False,
            capture_output=True,
            check=False,
        )
        if out.returncode != 0:
            return set()
        parts = out.stdout.split(b"\x00")
        files = set()
        for b in parts:
            if not b:
                continue
            try:
                files.add((root / b.decode("utf-8")).resolve())
            except Exception:
                continue
        return files
    except Exception:
        return set()


def _git_check_ignore(root: Path, path: Path) -> bool:
    try:
        out = subprocess.run(
            ["git", "check-ignore", "-q", str(path.relative_to(root))],
            cwd=str(root),
            capture_output=True,
            check=False,
        )
        return out.returncode == 0
    except Exception:
        return False


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description="Check repository cleanliness for GitHub publication.")
    parser.add_argument("--max-repo-mb", type=float, default=100.0, help="Warn if repo exceeds this size (MB).")
    parser.add_argument("--large-file-mb", type=float, default=5.0, help="Report tracked files larger than this (MB).")
    args = parser.parse_args(argv)

    root = _repo_root().resolve()
    all_files = _walk_files(root)
    tracked_set = _git_ls_files(root)

    infos: list[FileInfo] = []
    total = 0
    for p in all_files:
        try:
            size = p.stat().st_size
        except Exception:
            continue
        total += size
        infos.append(
            FileInfo(
                path=p,
                size_bytes=size,
                tracked=p.resolve() in tracked_set,
                ignored=_git_check_ignore(root, p),
            )
        )

    print(f"Repo root: {root}")
    print(f"Total size (excluding .git): {_human_bytes(total)}")

    max_bytes = int(args.max_repo_mb * 1024 * 1024)
    if total > max_bytes:
        print(f"WARNING: repo exceeds {args.max_repo_mb:.0f} MB (consider deleting ignored outputs before publishing).")

    large_tracked_bytes = int(args.large_file_mb * 1024 * 1024)
    large_tracked = sorted([i for i in infos if i.tracked and i.size_bytes > large_tracked_bytes], key=lambda x: x.size_bytes, reverse=True)
    if large_tracked:
        print("")
        print(f"Tracked files > {args.large_file_mb:.1f} MB:")
        for i in large_tracked:
            rel = i.path.relative_to(root)
            print(f"- {rel} ({_human_bytes(i.size_bytes)})")
    else:
        print("")
        print(f"No tracked files > {args.large_file_mb:.1f} MB found.")

    # Helpful: show largest files overall with ignore/tracked flags.
    largest = sorted(infos, key=lambda x: x.size_bytes, reverse=True)[:10]
    print("")
    print("Largest files (top 10):")
    for i in largest:
        rel = i.path.relative_to(root)
        tags = []
        if i.tracked:
            tags.append("tracked")
        if i.ignored:
            tags.append("ignored")
        tag_s = f" [{' '.join(tags)}]" if tags else ""
        print(f"- {rel} ({_human_bytes(i.size_bytes)}){tag_s}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))

