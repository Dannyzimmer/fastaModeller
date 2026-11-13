#!/usr/bin/env python3
"""Build fastaModeller with Nuitka inside Singularity and deploy the binary.

Usage:
    ./deploy.py [--config deploy-config.json] [--dry-run] [--verbose]
"""

from __future__ import annotations

import argparse
import json
import shutil
import stat
import subprocess
import sys
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="deploy-config.json", help="Deployment JSON file")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without running")
    parser.add_argument("--verbose", action="store_true", help="Print detailed progress")
    return parser.parse_args()


def load_config(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except OSError as exc:
        raise SystemExit(f"Error: cannot read '{path}': {exc}") from exc
    except json.JSONDecodeError as exc:
        raise SystemExit(f"Error: invalid JSON in '{path}': {exc}") from exc


def main() -> int:
    args = parse_args()
    config_file = Path(args.config)
    if not config_file.is_file():
        raise SystemExit(f"Error: '{config_file}' does not exist")

    cfg = load_config(config_file)
    sif = Path(cfg.get("singularity_image", ""))
    if not sif.is_file():
        raise SystemExit(f"Error: Singularity image '{sif}' not found")

    deploy_dirs = cfg.get("deploy_dirs", [])
    if not isinstance(deploy_dirs, list):
        raise SystemExit("Error: 'deploy_dirs' must be an array in the JSON")

    nuitka_cfg = cfg.get("nuitka", {})
    script = nuitka_cfg.get("script")
    out_name = nuitka_cfg.get("output_filename")
    if not script or not out_name:
        raise SystemExit("Error: 'nuitka.script' and 'nuitka.output_filename' are required")

    flags: list[str] = []
    if nuitka_cfg.get("remove_output", False):
        flags.append("--remove-output")
    flags.append("--lto=yes" if nuitka_cfg.get("lto", False) else "--lto=no")
    if nuitka_cfg.get("onefile", False):
        flags.append("--onefile")
    if nuitka_cfg.get("static_libpython", True) is False:
        flags.append("--static-libpython=no")

    out_dir = Path(nuitka_cfg.get("output_dir", "dist"))
    flags.extend([f"--output-dir={out_dir}", f"--output-filename={out_name}"])
    other_flags = nuitka_cfg.get("other_flags") or []
    if not isinstance(other_flags, list):
        raise SystemExit("Error: 'nuitka.other_flags' must be an array")
    flags.extend(str(flag) for flag in other_flags)

    out_dir.mkdir(parents=True, exist_ok=True)
    command = [
        "singularity",
        "exec",
        "--cleanenv",
        "--pwd",
        "/workspace/",
        "--bind",
        f"{Path.cwd()}:/workspace/",
        str(sif),
        "python3",
        "-m",
        "nuitka",
        *flags,
        script,
    ]

    if args.verbose or args.dry_run:
        print("Command:", " ".join(command))
    if args.dry_run:
        return 0

    result = subprocess.run(command, check=False)
    if result.returncode != 0:
        raise SystemExit(f"Error: Nuitka failed with exit code {result.returncode}")

    executable = out_dir / out_name
    if not executable.exists():
        raise SystemExit(f"Error: executable not found at '{executable}'")

    for destination in deploy_dirs:
        destination_path = Path(destination)
        destination_path.mkdir(parents=True, exist_ok=True)
        target = destination_path / executable.name
        print(f"Copying '{executable}' to '{target}'")
        shutil.copy2(executable, target)
        mode = target.stat().st_mode
        target.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    print("Deployment completed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
