"""Lightweight runtime regressions; no conda installation or HT29 data required."""

import ast
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from setup_bonsai import BONSAI_COMMIT, prepare_bonsai


class BonsaiRuntimeTests(unittest.TestCase):
    def test_missing_environment_is_created_and_reused(self):
        with tempfile.TemporaryDirectory() as directory:
            root, prefix = Path(directory).resolve() / "source", Path(directory).resolve() / "env"
            commands = []

            def run(command, **kwargs):
                commands.append(command)
                if command[:2] == ["git", "clone"]:
                    root.mkdir()
                if "create" in command:
                    (prefix / "bin").mkdir(parents=True)
                    (prefix / "bin/python").touch()
                return subprocess.CompletedProcess(command, 0)

            with patch.dict("os.environ", {"CONDA_EXE": "/test/conda"}), \
                 patch("setup_bonsai.subprocess.check_output", return_value=BONSAI_COMMIT + "\n"), \
                 patch("setup_bonsai.subprocess.run", side_effect=run):
                python = prepare_bonsai(root, prefix)
                self.assertEqual(python, prefix / "bin/python")
                self.assertIn(["/test/conda", "create", "--yes", "--prefix", str(prefix), "python=3.12", "pip"], commands)
                self.assertTrue((prefix / ".ht29_bonsai_revision").exists())
                commands.clear()
                prepare_bonsai(root, prefix)
                self.assertFalse(any("create" in c or "install" in c or "clone" in c for c in commands))
                self.assertTrue(any("check" in c for c in commands))

    def test_failed_install_is_not_marked_ready(self):
        with tempfile.TemporaryDirectory() as directory:
            root, prefix = Path(directory).resolve() / "source", Path(directory).resolve() / "env"
            root.mkdir()
            (prefix / "bin").mkdir(parents=True)
            (prefix / "bin/python").touch()

            def run(command, **kwargs):
                if "install" in command:
                    raise subprocess.CalledProcessError(1, command)
                return subprocess.CompletedProcess(command, 0)

            with patch("setup_bonsai.subprocess.check_output", return_value=BONSAI_COMMIT), \
                 patch("setup_bonsai.subprocess.run", side_effect=run):
                with self.assertRaises(subprocess.CalledProcessError):
                    prepare_bonsai(root, prefix)
            self.assertFalse((prefix / ".ht29_bonsai_revision").exists())

    def test_notebook_launch_uses_explicit_python_and_keeps_error_log(self):
        # Extract this dependency-free helper without importing the scientific stack.
        tree = ast.parse(Path(__file__).with_name("utils.py").read_text())
        function = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                        and n.name == "run_bonsai_from_notebook")
        scope = {"bonsai_run_status": lambda folder: "Inputs ready: test fixture"}
        exec(compile(ast.Module(body=[function], type_ignores=[]), "utils.py", "exec"), scope)
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            commands = []

            def fail(command, stdout, **kwargs):
                commands.append(command)
                stdout.write("fixture runtime error\n")
                return subprocess.CompletedProcess(command, 1)

            with patch("subprocess.run", side_effect=fail):
                with self.assertRaisesRegex(RuntimeError, "fixture runtime error"):
                    scope["run_bonsai_from_notebook"](folder, "/source", "/project", sys.executable)
            self.assertEqual(commands[0][:2], [sys.executable, "-u"])
            self.assertNotIn("conda", commands[0])
            self.assertEqual(len(list(folder.glob("bonsai_*.log"))), 1)


if __name__ == "__main__":
    unittest.main()
