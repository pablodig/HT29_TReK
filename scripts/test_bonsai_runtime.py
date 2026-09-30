"""Runtime regression checks without HT29 data or environment installation."""

import ast
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch


def load_runner(status):
    # Avoid importing the complete scientific stack for subprocess contract tests.
    tree = ast.parse(Path(__file__).with_name("utils.py").read_text())
    function = next(n for n in tree.body if isinstance(n, ast.FunctionDef)
                    and n.name == "run_bonsai_from_notebook")
    scope = {"bonsai_run_status": lambda folder: status}
    exec(compile(ast.Module(body=[function], type_ignores=[]), "utils.py", "exec"), scope)
    return scope["run_bonsai_from_notebook"]


class BonsaiRuntimeTests(unittest.TestCase):
    def test_kernel_python_and_backend_isolation(self):
        runner = load_runner("Inputs ready: test fixture")
        with tempfile.TemporaryDirectory() as directory:
            commands = []

            def fail(command, stdout, env, **kwargs):
                commands.append(command)
                self.assertEqual(env["MPLBACKEND"], "Agg")
                stdout.write("fixture runtime error\n")
                return subprocess.CompletedProcess(command, 1)

            with patch.dict(os.environ, {"MPLBACKEND": "module://matplotlib_inline.backend_inline"}), \
                 patch("subprocess.run", side_effect=fail):
                with self.assertRaisesRegex(RuntimeError, "fixture runtime error"):
                    runner(directory, "/source", "/project")
                self.assertEqual(os.environ["MPLBACKEND"], "module://matplotlib_inline.backend_inline")
            self.assertEqual(commands[0][:2], [sys.executable, "-u"])
            self.assertEqual(len(list(Path(directory).glob("bonsai_*.log"))), 1)

    def test_completed_tree_is_reused(self):
        with patch("subprocess.run") as run:
            load_runner("Ready to load")("/inputs", "/source", "/project")
            run.assert_not_called()

    def test_incomplete_run_is_preserved(self):
        with patch("subprocess.run") as run:
            with self.assertRaisesRegex(RuntimeError, "Started"):
                load_runner("Started but no complete tree")("/inputs", "/source", "/project")
            run.assert_not_called()


if __name__ == "__main__":
    unittest.main()
