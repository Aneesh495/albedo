"""Hosted acceptance: run the unmodified production endpoint with native J."""
import json
import math
import threading
import time
import unittest
from http.server import ThreadingHTTPServer
from urllib.request import urlopen

from server import AlbedoRequestHandler, COMPLETION_PREFIX, PIPELINE_TIMEOUT


class NativePipelineAcceptance(unittest.TestCase):
    def test_live_endpoint_completes_without_diagnostics(self):
        with ThreadingHTTPServer(("127.0.0.1", 0), AlbedoRequestHandler) as httpd:
            thread = threading.Thread(target=httpd.serve_forever, daemon=True)
            thread.start()
            try:
                started = time.monotonic()
                with urlopen(f"http://127.0.0.1:{httpd.server_port}/api/run_pipeline",
                             timeout=PIPELINE_TIMEOUT + 5) as response:
                    self.assertEqual(response.status, 200)
                    result = json.load(response)
                self.assertTrue(result["success"])
                self.assertEqual(result["error"], "")
                support = result["sample_support"]
                self.assertEqual((support["pixels"], support["bands"]), (64, 224))
                self.assertEqual(support["rank_ceiling"], 64)
                self.assertTrue(support["bands_exceed_pixels"])
                self.assertEqual(support["saturated"], support["estimated_rank"] == 64)
                lines = result["output"].strip().splitlines()
                self.assertTrue(lines[-1].startswith(COMPLETION_PREFIX))
                rmse = float(lines[-1][len(COMPLETION_PREFIX):].replace("_", "-"))
                self.assertTrue(math.isfinite(rmse) and rmse >= 0)
                print(f"Native viewer finished in {time.monotonic() - started:.3f}s; RMSE {rmse:.8g}")
            finally:
                httpd.shutdown()
                thread.join()


if __name__ == "__main__":
    unittest.main()
