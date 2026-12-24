import json
from pathlib import Path
import sys
import tempfile
import threading
import unittest
from urllib.error import HTTPError
from urllib.request import urlopen
from unittest.mock import patch

from server import AlbedoRequestHandler
import server


class PipelineEndpointTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        (root / "bin").mkdir()
        self.console = root / "bin" / "jconsole"
        self.enterContext(patch.object(server, "PROJECT_ROOT", str(root)))
        self.httpd = self.enterContext(server.http.server.ThreadingHTTPServer(
            ("127.0.0.1", 0), AlbedoRequestHandler))
        thread = threading.Thread(target=self.httpd.serve_forever, kwargs={"poll_interval": 0.02})
        thread.start()
        self.addCleanup(thread.join)
        self.addCleanup(self.httpd.shutdown)

    def request(self, source):
        self.console.write_text(f"#!{sys.executable}\nimport sys\ncommand = sys.stdin.read()\n{source}\n")
        self.console.chmod(0o755)
        try:
            response = urlopen(f"http://127.0.0.1:{self.httpd.server_port}/api/run_pipeline", timeout=3)
        except HTTPError as error:
            response = error
        with response:
            return response.status, json.load(response)

    def test_pipeline_script_loads_scene_before_generation(self):
        status, data = self.request(
            "load = command.index(\"load 'sim/synthetic_scene.ijs'\")\n"
            "generate = command.index('albedo_sim_generate_scene')\n"
            "assert load < generate\n"
            "print('PIPELINE_COMPLETE_RMSE: 0.25')")
        self.assertEqual(status, 200)
        self.assertTrue(data["success"])

    def test_rank_support_distinguishes_saturation_from_success(self):
        status, data = self.request("print('PIPELINE_SAMPLE_SUPPORT:64 64 224'); print('PIPELINE_COMPLETE_RMSE: 0.0')")
        self.assertEqual(status, 200)
        self.assertTrue(data['success'])
        self.assertEqual(data['sample_support'], {'estimated_rank':64,'pixels':64,'bands':224,
                         'rank_ceiling':64,'saturated':True,'bands_exceed_pixels':True})
        status, data = self.request("print('PIPELINE_SAMPLE_SUPPORT:5 64 224'); print('PIPELINE_COMPLETE_RMSE: 0.1')")
        self.assertFalse(data['sample_support']['saturated'])
        self.assertTrue(data['sample_support']['bands_exceed_pixels'])

    def test_malformed_rank_support_cannot_be_reported_as_valid(self):
        status, data = self.request("print('PIPELINE_SAMPLE_SUPPORT:65 64 224'); print('PIPELINE_COMPLETE_RMSE: 0.0')")
        self.assertEqual(status, 502)
        self.assertFalse(data['success'])

    def test_success_with_completion_line(self):
        status, data = self.request("print('PIPELINE_COMPLETE_RMSE: 0.25')")
        self.assertEqual(status, 200)
        self.assertTrue(data["success"])

    def test_valid_j_exponent_is_accepted(self):
        status, data = self.request("print('PIPELINE_COMPLETE_RMSE: 1.2e_05')")
        self.assertEqual(status, 200)
        self.assertTrue(data["success"])

    def test_nonfinite_rmse_does_not_succeed(self):
        status, data = self.request("print('PIPELINE_COMPLETE_RMSE: nan')")
        self.assertEqual(status, 502)
        self.assertFalse(data["success"])

    def test_timeout_is_reported(self):
        with patch.object(server, "PIPELINE_TIMEOUT", 0.15):
            status, data = self.request("import time; time.sleep(10)")
        self.assertEqual(status, 504)
        self.assertFalse(data["success"])

    def test_nonzero_exit_does_not_succeed(self):
        status, data = self.request("print('PIPELINE_COMPLETE_RMSE: 0.25'); sys.exit(2)")
        self.assertEqual(status, 502)
        self.assertFalse(data["success"])

    def test_missing_completion_line_does_not_succeed(self):
        status, data = self.request("print('incomplete output')")
        self.assertEqual(status, 502)
        self.assertFalse(data["success"])

    def test_diagnostics_do_not_succeed_even_after_completion_line(self):
        status, data = self.request(
            "print('PIPELINE_COMPLETE_RMSE: 0.25'); print('J evaluation failed', file=sys.stderr)")
        self.assertEqual(status, 502)
        self.assertFalse(data["success"])


if __name__ == "__main__":
    unittest.main()
