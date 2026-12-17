"""Exercise the test-runner command with a disposable fake J interpreter."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

RUNNER = Path(__file__).with_name("run_tests.py")


class RunnerDiagnostics(unittest.TestCase):
    def run_fixture(self, response):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for folder in ("bin", "scripts", "tests"):
                (root / folder).mkdir()
            shutil.copyfile(RUNNER, root / "scripts" / RUNNER.name)
            (root / "tests" / "test_one.ijs").write_text("NB. fixture\n", encoding="utf-8")
            j = root / "bin" / "jconsole"
            j.write_text("#!" + sys.executable + "\n" + response, encoding="utf-8")
            j.chmod(0o755)
            return subprocess.run(
                [sys.executable, str(root / "scripts" / RUNNER.name)],
                capture_output=True, text=True, env={**os.environ, "PYTHONNOUSERSITE": "1"},
                check=False,
            )

    def test_interpreter_error_on_stderr_does_not_pass(self):
        result = self.run_fixture(
            'import sys\nprint("    |domain error: verifier", file=sys.stderr)\n'
        )
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn("|domain error: verifier", result.stdout)

    def test_existing_stdout_failure_remains_a_failure(self):
        result = self.run_fixture('print("ASSERTION FAILED")\n')
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)

    def test_runner_uses_process_working_directory_without_j_chdir(self):
        result = self.run_fixture(
            'from pathlib import Path\n'
            'import sys\n'
            'assert Path("tests/test_one.ijs").is_file()\n'
            'script = sys.stdin.read()\n'
            'assert "load " in script\n'
            'assert "1!:44" not in script, script\n'
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_benign_runtime_message_does_not_fail_suite(self):
        result = self.run_fixture(
            'import sys\nprint("interpreter notice", file=sys.stderr)\nprint("ALL TESTS PASSED")\n'
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
