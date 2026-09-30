"""Check safe batch reruns and SLURM dispatch without HT29 data or a cluster."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

PROJECT = Path(__file__).resolve().parents[1]


class BonsaiRuntimeTests(unittest.TestCase):
    def run_cli(self, folder):
        # These early status checks must work before importing scientific dependencies.
        return subprocess.run([sys.executable, str(PROJECT / "scripts/run_bonsai.py"),
                               "--bonsai-root", "/unused-source", "--input-dir", str(folder),
                               "--skip-completed"], capture_output=True, text=True)

    def test_completed_tree_is_skipped(self):
        with tempfile.TemporaryDirectory() as directory:
            final = Path(directory) / "results/final_bonsai"
            final.mkdir(parents=True)
            for name in ("edgeInfo.txt", "vertInfo.txt", "metadata.json"):
                (final / name).touch()
            result = self.run_cli(directory)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn("Reusing completed tree", result.stdout)

    def test_started_run_is_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            config = Path(directory) / "bonsai_config.yaml"
            config.write_text("existing fit\n")
            result = self.run_cli(directory)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Run already started", result.stderr)
            self.assertEqual(config.read_text(), "existing fit\n")

    def test_incomplete_final_tree_is_not_skipped(self):
        with tempfile.TemporaryDirectory() as directory:
            final = Path(directory) / "results/final_bonsai"
            final.mkdir(parents=True)
            (final / "edgeInfo.txt").touch()
            result = self.run_cli(directory)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Run already started", result.stderr)

    def test_missing_manifest_reports_preparation_step(self):
        with tempfile.TemporaryDirectory() as directory:
            result = self.run_cli(directory)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Bonsai inputs missing", result.stderr)
            self.assertIn("prepare_bonsai_inputs.py", result.stderr)
            self.assertFalse((Path(directory) / "bonsai_config.yaml").exists())

    def test_slurm_routes_both_activity_endpoints(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            bin_dir = root / "bin"
            bin_dir.mkdir()
            profile = root / "etc/profile.d"
            profile.mkdir(parents=True)
            (profile / "conda.sh").write_text('conda() { [[ "$1" == "activate" && "$2" == "ht29_trek" ]]; }\n')
            conda = bin_dir / "conda"
            conda.write_text(f'#!/usr/bin/env bash\nprintf "%s\\n" "{root}"\n')
            python = bin_dir / "python"
            # Record arguments/backend/thread count instead of launching an expensive fit.
            python.write_text('#!/usr/bin/env bash\nprintf "%s\\n" "$@" "$MPLBACKEND" "$OMP_NUM_THREADS" >> "$DISPATCH_LOG"\n')
            for executable in (conda, python):
                executable.chmod(0o755)
            for task, timepoint, input_root in ((0, "1d", "/custom inputs"),
                                               (1, "4d", "/custom inputs"),
                                               (0, "1d", None)):
                log = root / f"dispatch_{task}.txt"
                if log.exists():
                    log.unlink()
                env = dict(os.environ, PATH=str(bin_dir) + os.pathsep + os.environ["PATH"],
                           PROJECT_ROOT=str(PROJECT), SLURM_ARRAY_TASK_ID=str(task),
                           SLURM_ARRAY_JOB_ID="test", CONDA_ENV="ht29_trek",
                           BONSAI_ROOT="/pinned/source", DISPATCH_LOG=str(log),
                           DATA_ROOT="/server/data/HT29_TReK_AJ065G_salvaged",
                           BONSAI_RUN_NAME="guide_responses_exploratory_v1",
                           MPLBACKEND="module://matplotlib_inline.backend_inline")
                command = ["bash", str(PROJECT / "slurms/run_ht29_trek_bonsai_activity.slurm")]
                if input_root is not None:
                    command.append(input_root)
                result = subprocess.run(command, env=env, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                args = log.read_text().splitlines()
                expected_root = input_root or "/server/data/HT29_TReK_AJ065G_salvaged/bonsai/guide_responses_exploratory_v1"
                self.assertIn(f"{expected_root}/{timepoint}_activity", args)
                self.assertIn("--skip-completed", args)
                self.assertLess(args.index("scripts/prepare_bonsai_inputs.py"), args.index("scripts/run_bonsai.py"))
                self.assertIn("--data-root", args)
                self.assertIn("--source-dataset", args)
                self.assertEqual(args[-2:], ["Agg", "1"])


if __name__ == "__main__":
    unittest.main()
