#!/usr/bin/env python3
"""
deploy.py: Build a Python script into a standalone executable using Nuitka inside Singularity,
and copy the resulting binary to one or more target directories, all driven by a JSON config.

Usage:
    ./deploy.py [--config deploy-config.json] [--dry-run] [--verbose]

Configuration file (JSON) example:
{
  "singularity_image": "/path/to/cli-deployment.sif",
  "deploy_dirs": [
    "/opt/apps/EnvHandler",
    "/home/user/bin"
  ],
  "nuitka": {
    "remove_output": true,
    "lto": false,
    "onefile": true,
    "static_libpython": false,
    "output_dir": "dist",
    "output_filename": "myCli",
    "script": "myCli.py",
    "other_flags": [
      "--include-data-files=config_template.json={MAIN_DIRECTORY}/somefile.txt"
    ]
  }
}
"""

import json
import subprocess
import sys
from pathlib import Path

def main():
    config_file = Path("deploy-config.json")
    if not config_file.is_file():
        print(f"Error: {config_file} does not exist", file=sys.stderr)
        sys.exit(1)

    cfg = json.loads(config_file.read_text())
    sif = Path(cfg.get("singularity_image", ""))
    if not sif.is_file():
        print(f"Error: Singularity image '{sif}' not found", file=sys.stderr)
        sys.exit(1)

    deploy_dirs = cfg.get("deploy_dirs", [])
    if not isinstance(deploy_dirs, list):
        print("Error: 'deploy_dirs' must be an array in the JSON", file=sys.stderr)
        sys.exit(1)

    nuitka_cfg = cfg.get("nuitka", {})
    # Build Nuitka flags
    flags = []
    if nuitka_cfg.get("remove_output", False):
        flags.append("--remove-output")
    if nuitka_cfg.get("lto", False):
        flags.append("--lto=yes")
    else:
        flags.append("--lto=no")
    if nuitka_cfg.get("onefile", False):
        flags.append("--onefile")
    if nuitka_cfg.get("static_libpython", True) is False:
        flags.append("--static-libpython=no")
    out_dir = nuitka_cfg.get("output_dir", "dist")
    out_name = nuitka_cfg.get("output_filename")
    script = nuitka_cfg.get("script")
    other_flags = nuitka_cfg.get("other_flags")
    flags += [f"--output-dir={out_dir}", f"--output-filename={out_name}"]
    for flag in other_flags:
        flags.append(flag)

    # Create output directory
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    print(f"Compiling with Nuitka: {script}, flags: {flags}")
    cmd = [
        "singularity", "exec", "--cleanenv",
        "--bind", f"{Path.cwd()}:/workspace/",
        str(sif),
        "bash", "-lc",
        f"cd /workspace/ && python3 -m nuitka {' '.join(flags)} {script}"
    ]
    result = subprocess.run(cmd)
    if result.returncode != 0:
        print("Error: Nuitka failed", file=sys.stderr)
        sys.exit(result.returncode)

    exec_path = Path(out_dir) / out_name
    if not exec_path.exists():
        print(f"Error: executable not found at '{exec_path}'", file=sys.stderr)
        sys.exit(1)

    for d in deploy_dirs:
        dest = Path(d)
        print(f"Copying '{exec_path}' to '{dest}'")
        dest.mkdir(parents=True, exist_ok=True)
        (dest / exec_path.name).write_bytes(exec_path.read_bytes())
    print("Deployment completed.")

if __name__ == "__main__":
    main()
