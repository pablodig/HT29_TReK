"""Run one exported 08b guide-level Bonsai analysis in an allocated CPU session."""

import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import random
import runpy
import subprocess
import sys

BONSAI_COMMIT = "b16ef6f0a164610327022c7d0b92de82b3596aad"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bonsai-root", type=Path, required=True)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--skip-completed", action="store_true",
                        help="Reuse a complete tree; never overwrite an unfinished fit.")
    args = parser.parse_args()
    # This script also supports direct terminal execution with an inherited backend.
    os.environ["MPLBACKEND"] = "Agg"
    root, folder = args.bonsai_root.resolve(), args.input_dir.resolve()
    config, output = folder / "bonsai_config.yaml", folder / "results"
    finals = list(output.glob("final_bonsai*/edgeInfo.txt"))
    if args.skip_completed and len(finals) == 1 and all(
        (finals[0].parent / name).is_file() for name in ("vertInfo.txt", "metadata.json")
    ):
        print("Reusing completed tree:", finals[0].parent, flush=True)
        return
    if config.exists() or output.exists():
        raise FileExistsError(
            f"Run already started at {folder}. It may still be running; inspect its logs/job status. "
            "Existing files are preserved. A stopped fit is not automatically resumed."
        )
    required = ("input_manifest.json", "features.txt", "cellID.txt", "geneID.txt", "annotations/guides.tsv")
    missing = [name for name in required if not (folder / name).is_file()]
    if missing:
        raise FileNotFoundError(
            f"Bonsai inputs missing in {folder}: {', '.join(missing)}. "
            "Submit slurms/run_ht29_trek_bonsai_activity.slurm to prepare inputs and fit, "
            "or run scripts/prepare_bonsai_inputs.py first."
        )
    if not (root / "bonsai/bonsai_main.py").is_file():
        raise FileNotFoundError(f"Bonsai source missing at {root}; see the repository README setup instructions.")
    # Check dependencies before creating a config, so environment errors leave inputs reusable.
    import numpy
    import scipy
    import pandas
    import sklearn
    import matplotlib
    import ruamel.yaml
    import psutil
    manifest = json.loads((folder / "input_manifest.json").read_text())
    if manifest["uncertainty_mode"] != "exploratory_small_error":
        raise ValueError("This runner supports only the documented exploratory mode.")
    revision = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"], text=True).strip()
    if revision != BONSAI_COMMIT:
        raise ValueError(f"Use the reviewed Bonsai revision {BONSAI_COMMIT}; found {revision}.")
    subprocess.run(["git", "-C", str(root), "diff", "--exit-code", "HEAD", "--", "bonsai", "downstream_analyses"], check=True)
    # Disable feature filtering and featurewise scaling to preserve the input geometry.
    command = [sys.executable, str(root / "bonsai/create_config_file.py"),
               "--new_yaml_path", str(config), "--dataset", manifest["dataset_label"],
               "--data_folder", str(folder), "--results_folder", str(output),
               "--filenames_data", "features.txt", "--input_is_sanity_output", "False",
               "--zscore_cutoff", "-1", "--rescale_by_var", "False",
               "--pickup_intermediate", "False"]
    subprocess.run(command, cwd=root, check=True)
    # Keep this first implementation single-process and reproducible; no SLURM requests are changed.
    for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[variable] = "1"
    packages = {name: importlib.metadata.version(name) for name in
                ("numpy", "scipy", "pandas", "scikit-learn", "matplotlib", "ruamel.yaml", "psutil")}
    record = {"bonsai_commit": revision, "seed": 42, "python": sys.version,
              "packages": packages, "config_command": command, **manifest}
    with (folder / "run_provenance.json").open("x") as handle:
        json.dump(record, handle, indent=2)
    import numpy as np
    random.seed(42)
    np.random.seed(42)  # The reviewed upstream random-search code also uses seed 42.
    sys.path.insert(0, str(root))
    sys.argv = [str(root / "bonsai/bonsai_main.py"), "--config_filepath", str(config), "--step", "all"]
    # Upstream sometimes exits with code 0 after an input error; still require a final tree.
    try:
        runpy.run_path(sys.argv[0], run_name="__main__")
    except SystemExit as error:
        if error.code not in (None, 0):
            raise
    if not list(output.glob("final_bonsai*/edgeInfo.txt")):
        raise RuntimeError("Bonsai did not produce a final tree; inspect its log.")


if __name__ == "__main__":
    main()
