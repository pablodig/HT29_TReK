"""Prepare one 08b activity input set from existing 07b matrices before a batch fit."""

import argparse
import json
from pathlib import Path


def prepare_inputs(data_root, source_dataset, timepoint, output_dir):
    """Reuse complete exports; create missing exports without changing upstream data."""
    folder = Path(output_dir) / f"{timepoint}_activity"
    required = ("input_manifest.json", "features.txt", "cellID.txt", "geneID.txt", "annotations/guides.tsv")
    if folder.exists():
        missing = [name for name in required if not (folder / name).is_file()]
        if missing:
            raise FileNotFoundError(
                f"Incomplete Bonsai input directory {folder}: missing {', '.join(missing)}. "
                "Existing files are preserved; inspect the directory before preparing a new run."
            )
        manifest = json.loads((folder / "input_manifest.json").read_text())
        if (manifest["source_dataset"], manifest["timepoint"], manifest["layer"]) != (source_dataset, timepoint, "activity"):
            raise ValueError(f"Input manifest does not match the requested dataset/timepoint/activity: {folder}")
        print("Reusing exported inputs:", folder, flush=True)
        return

    # Import the scientific stack only when a missing export actually needs preparation.
    from utils import load_bonsai_input_matrices, export_bonsai_inputs
    expression, activity, metadata, signature_path, activity_path = load_bonsai_input_matrices(
        data_root, source_dataset, timepoint,
    )
    export_bonsai_inputs(expression, activity, metadata, output_dir, source_dataset,
                         signature_path, activity_path, (timepoint,), layers=("activity",))
    print("Prepared activity inputs:", folder, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--source-dataset", required=True)
    parser.add_argument("--timepoint", choices=("1d", "4d"), required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    prepare_inputs(args.data_root, args.source_dataset, args.timepoint, args.output_dir)


if __name__ == "__main__":
    main()
