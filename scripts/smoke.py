"""Exercise the CLI and HTTP object store against the NetCDF example."""
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from threading import Thread

config = json.loads(Path("examples/panel.json").read_text())
handler = partial(SimpleHTTPRequestHandler, directory="crates/climgrid-core/tests/data/air.zarr")
with TemporaryDirectory() as tmp, ThreadingHTTPServer(("127.0.0.1", 0), handler) as server:
    Thread(target=server.serve_forever, daemon=True).start()
    def run(name):
        spec = Path(tmp) / "task.json"
        spec.write_text(json.dumps(config))
        path = Path(tmp) / name
        subprocess.run(["target/release/climgrid", spec, path], check=True)
        return path.read_bytes()
    baseline = run("nc.parquet")
    config["x"] = {"format": "zarr", "path": "http://127.0.0.1:%d" % server.server_port}
    assert run("zarr.parquet") == baseline
    config["x"] = {"format": "grib2", "path": "crates/climgrid-core/tests/data/air.grib2",
                   "variable": "*"}
    assert run("grib.parquet") == baseline
    server.shutdown()
    if os.getenv("CLIMGRID_TEST_HTTPS"):
        config["x"] = {
            "format": "zarr",
            "path": "https://raw.githubusercontent.com/deluair/climgrid-rs/"
                    "75cab60414bfe997be7e0ede5c1b2634d5075398/crates/climgrid-core/tests/data/air.zarr",
        }
        assert run("https.parquet") == baseline
