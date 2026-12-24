#!/usr/bin/env python3
"""
Albedo Hyperspectral Web Visualizer Server.
Serves static assets and provides lightweight JSON API endpoints for
inspecting synthetic scenes, running live J unmixing pipelines, and viewing diagnostics.
"""

import os
import sys
import http.server
import socketserver
import json
import subprocess
import math
import shutil

PORT = 8080
PIPELINE_TIMEOUT = 10
COMPLETION_PREFIX = "PIPELINE_COMPLETE_RMSE:"
SUPPORT_PREFIX = "PIPELINE_SAMPLE_SUPPORT:"
VIEWER_DIR = os.path.dirname(os.path.abspath(__file__))
PROJECT_ROOT = os.path.dirname(VIEWER_DIR)

class AlbedoRequestHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=VIEWER_DIR, **kwargs)

    def do_GET(self):
        if self.path == "/api/status":
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.end_headers()
            status = {
                "engine": "Albedo Hyperspectral Engine",
                "version": "1.0.0",
                "core_language": "J904",
                "bands": 224,
                "range_nm": [400.0, 2500.0],
                "status": "online"
            }
            self.wfile.write(json.dumps(status).encode("utf-8"))
        elif self.path == "/api/run_pipeline":
            # Invoke J pipeline
            jconsole = os.path.join(PROJECT_ROOT, "bin", "jconsole")
            if not os.path.isfile(jconsole):
                jconsole = shutil.which("jconsole")
            if not jconsole:
                return self._json(503, {"success": False, "error": "J console is not installed"})
            
            cmd = """
load 'pipeline/pipeline_unmix.ijs'
load 'sim/synthetic_scene.ijs'
'RadCube ReflNoisy A_gt M_true Wvls Plume'=: albedo_sim_generate_scene (8; 8; 30.0)
'BoaCube M_est Abundances dim_k rmse'=: (Wvls; 120; 35.0) albedo_pipeline_unmix_run_unmixing_pipeline RadCube
echo 'PIPELINE_SAMPLE_SUPPORT:', (": dim_k), ' ', (": */ }. $ RadCube), ' ', (": {. $ RadCube)
echo 'PIPELINE_COMPLETE_RMSE:', (": rmse)
exit 0
"""
            try:
                proc = subprocess.run(
                    [jconsole], input=cmd, capture_output=True, text=True,
                    timeout=PIPELINE_TIMEOUT, cwd=PROJECT_ROOT,
                )
            except subprocess.TimeoutExpired:
                return self._json(504, {"success": False, "error": "J pipeline timed out"})
            except OSError:
                return self._json(503, {"success": False, "error": "Could not start J console"})

            lines = [line.strip() for line in proc.stdout.splitlines() if line.strip()]
            completed = False
            if lines and lines[-1].startswith(COMPLETION_PREFIX):
                value = lines[-1][len(COMPLETION_PREFIX):].strip().replace("_", "-")
                try:
                    rmse = float(value)
                    completed = math.isfinite(rmse) and rmse >= 0
                except ValueError:
                    pass
            markers = [line[len(SUPPORT_PREFIX):].split() for line in lines if line.startswith(SUPPORT_PREFIX)]
            sample_support = None
            if markers:
                try:
                    if len(markers) != 1:
                        raise ValueError("multiple support markers")
                    rank, pixels, bands = map(int, markers[0])
                    ceiling = min(pixels, bands)
                    if not 1 <= rank <= ceiling:
                        raise ValueError("invalid rank support")
                    sample_support = {"estimated_rank":rank,"pixels":pixels,"bands":bands,
                                      "rank_ceiling":ceiling,"saturated":rank==ceiling,
                                      "bands_exceed_pixels":bands>pixels}
                except ValueError:
                    completed = False
            if proc.returncode or proc.stderr.strip() or not completed:
                return self._json(502, {"success": False, "error": "J pipeline did not complete",
                                        "output": proc.stdout, "diagnostics": proc.stderr})
            return self._json(200, {"success": True, "output": proc.stdout, "error": proc.stderr,
                                    "sample_support": sample_support})
        else:
            super().do_GET()

    def _json(self, status, payload):
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def main():
    port = int(sys.argv[1]) if len(sys.argv) > 1 else PORT
    with socketserver.TCPServer(("", port), AlbedoRequestHandler) as httpd:
        print(f"Albedo Hyperspectral Visualizer serving at http://127.0.0.1:{port}")
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("\nShutting down server.")
            httpd.shutdown()

if __name__ == "__main__":
    main()
