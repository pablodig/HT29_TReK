"""Prepare the isolated Bonsai runtime used by notebook 08b; safe to rerun."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess

from run_bonsai import BONSAI_COMMIT


def prepare_bonsai(bonsai_root, env_prefix):
    """Install the pinned source and dependencies without changing the notebook kernel."""
    root, prefix = Path(bonsai_root).resolve(), Path(env_prefix).resolve()
    python = prefix / "bin/python"
    marker = prefix / ".ht29_bonsai_revision"
    conda = os.environ.get("CONDA_EXE") or shutil.which("conda")
    if not python.is_file() and not conda:
        raise RuntimeError("Conda is required for setup. Start Jupyter with conda available via CONDA_EXE or PATH.")

    # Clone only into a new directory; never reset an existing source checkout.
    if not root.exists():
        root.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "https://github.com/dhdegroot/Bonsai-data-representation.git", str(root)], check=True)
        subprocess.run(["git", "-C", str(root), "checkout", BONSAI_COMMIT], check=True)
    revision = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    if revision != BONSAI_COMMIT:
        raise RuntimeError(f"Bonsai source at {root} is {revision}; expected {BONSAI_COMMIT}. Use a new BONSAI_ROOT for a clean pinned installation.")
    subprocess.run(["git", "-C", str(root), "diff", "--exit-code", "HEAD", "--",
                    "bonsai", "downstream_analyses", "requirements.txt"], check=True)

    # An explicit prefix avoids conda's user-specific named-environment search paths.
    if not python.is_file():
        if prefix.exists():
            raise RuntimeError(f"Incomplete environment at {prefix}. Inspect it or select a new BONSAI_ENV_PREFIX; nothing was deleted.")
        prefix.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([conda, "create", "--yes", "--prefix", str(prefix), "python=3.12", "pip"], check=True)
    if not marker.exists() or marker.read_text().strip() != BONSAI_COMMIT:
        subprocess.run([str(python), "-m", "pip", "install", "-r", str(root / "requirements.txt")], check=True)

    # Detect installation problems before the runner creates any analysis outputs.
    subprocess.run([str(python), "-m", "pip", "check"], check=True)
    subprocess.run([str(python), "-c",
                    "import numpy, scipy, pandas, sklearn, matplotlib, ruamel.yaml, psutil"], check=True)
    marker.write_text(BONSAI_COMMIT + "\n")
    print("Bonsai runtime ready:", python, flush=True)
    return python


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bonsai-root", type=Path, required=True)
    parser.add_argument("--env-prefix", type=Path, required=True)
    args = parser.parse_args()
    prepare_bonsai(args.bonsai_root, args.env_prefix)


if __name__ == "__main__":
    main()
