"""Regression for interpreter runs that return 0 after an aborted script."""
import unittest
from unittest.mock import patch, Mock
import run_tests


class SuiteOutcomeTests(unittest.TestCase):
    def test_zero_exit_with_interpreter_error(self):
        self.assertFalse(run_tests.suite_succeeded(0, 'intro\n', '|rank error\n'))
        self.assertFalse(run_tests.suite_succeeded(0, 'ALL TESTS PASSED\n', '|rank error\n'))

    def test_missing_or_nonterminal_success(self):
        for output in ('', 'intro\n', 'ALL TESTS PASSED\nmore work\n', 'not ALL TESTS PASSED\n'):
            with self.subTest(output=output):
                self.assertFalse(run_tests.suite_succeeded(0, output, ''))

    def test_both_real_completion_formats(self):
        self.assertTrue(run_tests.suite_succeeded(0, '    Passed: 3/3\n    ALL TESTS PASSED\n   ', ''))
        self.assertTrue(run_tests.suite_succeeded(0, 'intro\nAMSD tests passed successfully.\n', '   '))
        self.assertFalse(run_tests.suite_succeeded(1, 'ALL TESTS PASSED\n', ''))
        self.assertFalse(run_tests.suite_succeeded(0, '[FAIL] assertion\nALL TESTS PASSED\n', ''))

    def test_runner_sets_cwd_without_invalid_interpreter_chdir(self):
        proc = Mock(returncode=0)
        proc.communicate.return_value = ("ALL TESTS PASSED\n", "")
        with patch("run_tests.subprocess.Popen", return_value=proc) as popen:
            run_tests.run_suite("jconsole", "/tmp/a'b.ijs", "/tmp/my project")
        self.assertEqual(popen.call_args.kwargs["cwd"], "/tmp/my project")
        self.assertEqual(proc.communicate.call_args.kwargs["input"], "load '/tmp/a''b.ijs'\nexit 0\n")

    def test_main_rejects_aborted_zero_exit_suite(self):
        with patch("run_tests.find_jconsole", return_value="jconsole"), \
             patch("run_tests.glob.glob", return_value=["/tmp/test_case.ijs"]), \
             patch("run_tests.run_suite", return_value=(0, "intro\n", "|rank error\n", .01)):
            with self.assertRaises(SystemExit) as stopped:
                run_tests.main()
        self.assertEqual(stopped.exception.code, 1)


class BenchmarkOutcomeTests(unittest.TestCase):
    def test_only_complete_ordered_benchmark_transcript_is_accepted(self):
        import run_benchmarks
        rows=[f"{i}. Kernel {i}: {i*3} ms" for i in range(1,11)]
        complete="\n".join(rows+["BENCHMARK RUN COMPLETED"])
        self.assertEqual(len(run_benchmarks.parse_benchmarks(0,complete,"")),10)
        invalid=[("", ""),("\n".join(rows[:-1]+["BENCHMARK RUN COMPLETED"]), ""),
                 ("\n".join(rows+[rows[-1],"BENCHMARK RUN COMPLETED"]), ""),
                 (complete+"\ntrailing work",""), (complete,"|rank error"),
                 (complete.replace("6. Kernel","5. Kernel"),""),
                 (complete.replace("6. Kernel 6: 18 ms","6. Kernel 6: 18 ms garbage"),"")]
        for out,err in invalid:
            with self.subTest(out=out,err=err),self.assertRaises(ValueError):
                run_benchmarks.parse_benchmarks(0,out,err)
        with self.assertRaises(ValueError):run_benchmarks.parse_benchmarks(1,complete,"")

    def test_main_rejects_vacuously_successful_partial_benchmark(self):
        from contextlib import redirect_stdout, redirect_stderr
        from io import StringIO
        import run_benchmarks
        p=Mock(returncode=0,stdout="1. First: 0 ms\n",stderr="")
        with patch("run_benchmarks.subprocess.run",return_value=p),redirect_stdout(StringIO()) as out,redirect_stderr(StringIO()):
            with self.assertRaises(SystemExit) as stopped:
                run_benchmarks.main()
            self.assertEqual(stopped.exception.code,1)
            self.assertNotIn("ALL BENCHMARKS COMPLETED SUCCESSFULLY",out.getvalue())
