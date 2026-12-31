"""Exercise the CLI and HTTP object store against the NetCDF example."""

import csv
import gzip
import json
import os
import subprocess
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Thread

config = json.loads(Path("examples/panel.json").read_text())
handler = partial(
    SimpleHTTPRequestHandler, directory="crates/climgrid-core/tests/data/air.zarr"
)
with (
    TemporaryDirectory() as tmp,
    ThreadingHTTPServer(("127.0.0.1", 0), handler) as server,
):
    Thread(target=server.serve_forever, daemon=True).start()

    def run(name):
        spec = Path(tmp) / "task.json"
        spec.write_text(json.dumps(config))
        path = Path(tmp) / name
        subprocess.run(["target/release/climgrid", spec, path], check=True)
        return path.read_bytes()

    baseline = run("nc.parquet")
    # Use the same six cells and three frames as the independent binary encoders.
    with gzip.open("data/air_201301.csv.gz", "rt") as f:
        records = [
            r
            for r in csv.DictReader(f)
            if int(r["hour"]) < 18 and float(r["lat"]) >= 72.5
        ]
    for fmt in ("csv", "json", "jsonl"):
        path = Path(tmp) / f"air.{fmt}"
        if fmt == "csv":
            with path.open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=list(records[0]))
                writer.writeheader()
                writer.writerows(records)
        elif fmt == "json":
            path.write_text(json.dumps(records))
        else:
            path.write_text("\n".join(map(json.dumps, records)))
        config["x"] = {
            "format": fmt,
            "path": str(path),
            "columns": ["200", "202.5", "205"],
            "scale_factor": 0.01,
        }
        assert run(fmt + ".parquet") == baseline
    config["x"] = {"format": "zarr", "path": f"http://127.0.0.1:{server.server_port}"}
    assert run("zarr.parquet") == baseline
    config["x"] = {
        "format": "grib2",
        "path": "crates/climgrid-core/tests/data/air.grib2",
        "variable": "*",
    }
    assert run("grib.parquet") == baseline
    server.shutdown()
    if os.getenv("CLIMGRID_TEST_HTTPS"):
        config["x"] = {
            "format": "zarr",
            "path": "https://raw.githubusercontent.com/deluair/climgrid-rs/"
            "75cab60414bfe997be7e0ede5c1b2634d5075398/crates/climgrid-core/tests/data/air.zarr",
        }
        assert run("https.parquet") == baseline
