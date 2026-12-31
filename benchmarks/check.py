"""Prepare identical inputs outside timers and require bitwise output parity."""
import hashlib
import json
import platform
from pathlib import Path
from statistics import median
import subprocess
import sys
import time

import numpy as np
import scipy
from scipy.io import netcdf_file
from scipy.sparse import csr_matrix

assert sys.byteorder == "little"
target = Path("target")
source = target / "air.nc"
url = "https://raw.githubusercontent.com/pydata/xarray-data/master/air_temperature.nc"
if not source.exists():
    subprocess.run(["curl", "-fLsS", "--retry", "3", url, "-o", source], check=True)
digest = hashlib.sha256(source.read_bytes()).hexdigest()
assert digest == "c606b89c35970a2983b914b76df4adbb409003ef34aa7cfd7f582e41f307482b"
with netcdf_file(source, mmap=False) as f:
    var = f.variables["air"]
    air = var[:].astype("f8") * float(var.scale_factor) - 273.15
    lat = f.variables["lat"][:].astype("f8")
assert air.shape == (2920, 25, 53)
area = np.deg2rad(2.5) * (np.sin(np.deg2rad(lat+1.25)) - np.sin(np.deg2rad(lat-1.25)))
weights = area.repeat(53)
matrix = csr_matrix((weights, np.arange(weights.size), np.arange(26)*53), shape=(25,1325))
with (target / "input.bin").open("wb") as f:
    weights.tofile(f)
    air.tofile(f)
air = air.reshape(len(air), -1)
out = np.empty((len(air), 25))
times = {"python": []}
for run in range(11):
    start = time.perf_counter()
    for x, row in zip(air, out):
        valid = np.isfinite(x)
        den = matrix @ valid
        num = matrix @ ((x > 30) & valid)
        np.divide(num, den, out=row, where=den > 0)
        row[den == 0] = np.nan
    elapsed = time.perf_counter() - start
    if run >= 2:
        times["python"].append(elapsed)

def command(*args):
    return subprocess.check_output(args, text=True).strip()

subprocess.run(["clang", "-O3", "-ffp-contract=off", "benchmarks/reference.c",
                "-o", target / "reference", "-lm"], check=True)
checksums = {"python": hashlib.sha256(out.tobytes()).hexdigest()}
for name, exe in [("c", "reference"), ("rust", "release/kernel")]:
    path = target / (name + ".bin")
    times[name] = list(map(float, command(target / exe, target / "input.bin", path).split()))
    assert len(times[name]) == 9 and min(times[name]) > 0
    actual = path.read_bytes()
    checksums[name] = hashlib.sha256(actual).hexdigest()
    assert actual == out.tobytes(), checksums

med = {k: median(v)*1000 for k, v in times.items()}
results = dict(dataset=url, input_sha256=digest, shape=[2920,25,53],
               kernel="finite-area fraction above 30 C per latitude band and frame",
               warmups=2, runs=9, seconds=times, median_ms=med,
               speedup_vs={k: med[k]/med["rust"] for k in ("python","c")},
               output_sha256=checksums, checksum=float(out.sum()),
               host=platform.platform(), cpu=platform.processor(),
               rustc=command("rustc","-V"), clang=command("clang","--version").splitlines()[0],
               python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
if sys.platform == "darwin":
    results["cpu"] = command("sysctl","-n","machdep.cpu.brand_string")
Path("benchmarks/results.json").write_text(json.dumps(results, indent=2)+"\n")
print(med, results["speedup_vs"], checksums["rust"])
