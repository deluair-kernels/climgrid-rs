"""Same-host in-process comparisons on the complete committed NCEP cube."""

import hashlib
import json
import math
import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory

import numpy as np
import scipy
from scipy.sparse import csr_matrix

from data import ERCOT, FILES, SOURCE, URL, inputs, sha


def command(*args, cwd=None):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def fractions(x):
    valid = np.isfinite(x)
    den = valid.sum(axis=2)
    num = ((x > 30) & valid).sum(axis=2)
    return np.divide(num, den, where=den > 0, out=np.full(den.shape, np.nan))


def degree_days(lo, hi):
    def above(k):
        d = (lo + hi) * 0.5 - k
        a = (hi - lo) * 0.5
        crossing = (lo < k) & (hi > k)
        z = np.maximum(d, 0)
        t = np.arccos(np.clip(-d[crossing] / a[crossing], -1, 1))
        z[crossing] = (d[crossing] * t + a[crossing] * np.sin(t)) / np.pi
        return z

    g = above(10) - above(30)
    g[~(np.isfinite(lo) & np.isfinite(hi) & (lo <= hi))] = np.nan
    return np.nanmean(g, axis=2)


def measure(fn):
    samples = []
    for run in range(11):
        start = time.perf_counter_ns()
        out = fn()
        elapsed = (time.perf_counter_ns() - start) / 1e6
        if run >= 2:
            samples.append(elapsed)
    return samples, out


def summary(samples, actual, reference):
    assert len(samples) == 9 and min(samples) > 0
    assert actual.shape == reference.shape and np.isfinite(actual).all()
    error = float(np.max(np.abs(actual - reference)))
    checksum = math.fsum(actual.flat)
    delta = abs(checksum - math.fsum(reference.flat))
    assert error <= 1e-10 and delta <= 1e-10, (error, delta)
    return {
        "samples_ms": samples,
        "median_ms": median(samples),
        "sha256": hashlib.sha256(actual.tobytes()).hexdigest(),
        "checksum": checksum,
        "checksum_abs_diff": delta,
        "max_abs_error": error,
    }


def run(tmp):
    if sys.byteorder != "little" or not __debug__:
        raise RuntimeError("requires a little-endian host with assertions enabled")
    air, hashes = inputs()
    assert air.shape == (2920, 25, 53) and np.isfinite(air).all()
    days = air.reshape(730, 4, 25, 53)
    low, high = days.min(axis=1), days.max(axis=1)
    path = tmp / "input.bin"
    with path.open("wb") as f:
        for array in (air, low, high):
            array.tofile(f)
    source_edges = np.deg2rad(76.25 - 2.5 * np.arange(26))
    target_edges = np.deg2rad([76.25, 65, 52.5, 40, 27.5, 13.75])
    lower = np.maximum(target_edges[1:, None], source_edges[1:])
    upper = np.minimum(target_edges[:-1, None], source_edges[:-1])
    weights = np.maximum(np.sin(upper) - np.sin(lower), 0) * np.deg2rad(2.5)
    weights.tofile(tmp / "weights.bin")
    cell_area = -np.diff(np.sin(source_edges)) * np.deg2rad(2.5)
    assert np.allclose(weights.sum(axis=0), cell_area, rtol=0, atol=1e-16)

    def remap():
        valid = np.isfinite(air)
        den = valid.sum(axis=2) @ weights.T
        num = np.where(valid, air, 0).sum(axis=2) @ weights.T
        return np.divide(num, den, where=den > 0, out=np.full(den.shape, np.nan))

    darwin = sys.platform == "darwin"
    cpu = (
        command("sysctl", "-n", "machdep.cpu.brand_string")
        if darwin
        else platform.processor()
    )
    native = (
        "-mcpu=native"
        if platform.machine() in ("arm64", "aarch64")
        else "-march=native"
    )
    flags = ["-O3", native, "-ffp-contract=off", "-pthread"]
    c = tmp / "reference"
    subprocess.run(
        ["clang", *flags, "benchmarks/reference.c", "-o", c, "-lm"], check=True
    )
    results = {
        "host": platform.platform(),
        "cpu": cpu,
        "logical_cpus": os.cpu_count(),
        "memory_bytes": int(command("sysctl", "-n", "hw.memsize")) if darwin else None,
        "rustc": command("rustc", "-V"),
        "rustflags": os.environ.get("RUSTFLAGS", ""),
        "clang": command("clang", "--version").splitlines()[0],
        "clang_flags": flags,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "Rscript": shutil.which("Rscript"),
        "source": URL,
        "source_sha256": SOURCE,
        "files_sha256": hashes,
        "input_sha256": sha(path),
        "shape": air.shape,
        "warmups": 2,
        "runs": 9,
        "reference": "numpy",
        "metrics": {
            "exceed": "finite area fraction above 30 C by latitude and six-hour frame",
            "gdd": "single-sine GDD (10 C base, 30 C cap) from four samples per day by latitude",
            "remap": "conservative mean in C to latitude edges 76.25, 65, 52.5, 40, 27.5, 13.75 degrees north",
        },
        "workloads": {},
    }
    results["weights_sha256"] = sha(tmp / "weights.bin")
    measurements = {}
    for engine, cmd, cwd in [
        ("clang", [c], tmp),
        ("rust", ["target/release/kernel", tmp, ERCOT, *FILES], None),
    ]:
        for line in command(*cmd, cwd=cwd).splitlines():
            name, threads, seconds = line.split()
            key = (name, engine, int(threads))
            measurements.setdefault(key, []).append(float(seconds) * 1000)

    # A second Python implementation uses batched sparse products.
    bands = csr_matrix(
        (np.ones(1325), np.arange(1325), np.arange(26) * 53), shape=(25, 1325)
    )

    def sparse():
        x = air.reshape(2920, -1)
        valid = np.isfinite(x)
        den = (bands @ valid.T).T
        num = (bands @ ((x > 30) & valid).T).T
        return np.divide(num, den, where=den > 0, out=np.full(den.shape, np.nan))

    for name, fn in [
        ("exceed", lambda: fractions(air)),
        ("gdd", lambda: degree_days(low, high)),
        ("remap", remap),
    ]:
        samples, ref = measure(fn)
        engines = {"numpy": summary(samples, ref, ref)}
        if name == "remap":
            source_integral = air.sum(axis=2) @ cell_area
            areas = weights.sum(axis=1) * 53
        if name == "exceed":
            engines["scipy"] = summary(*measure(sparse), ref)
        for (work, engine, workers), samples in measurements.items():
            if work == name:
                values = np.fromfile(
                    tmp / f"{engine}-{name}-{workers}.bin", dtype="<f8"
                )
                actual = values.reshape(ref.shape)
                stats = summary(samples, actual, ref)
                if name == "remap":
                    error = float(np.max(np.abs(actual @ areas - source_integral)))
                    assert error < 1e-10
                    stats["max_integral_error_c_sr"] = error
                engines[f"{engine}_{workers}"] = stats
        for workers in (1, 8):
            assert engines[f"rust_{workers}"]["sha256"] == engines["rust_1"]["sha256"]
            assert engines[f"clang_{workers}"]["sha256"] == engines["clang_1"]["sha256"]
        for key, stats in engines.items():
            for workers in (1, 8):
                stats[f"speedup_rust_{workers}"] = (
                    stats["median_ms"] / engines[f"rust_{workers}"]["median_ms"]
                )
            print(
                name,
                key,
                stats["median_ms"],
                stats["max_abs_error"],
                stats["checksum_abs_diff"],
            )
        results["workloads"][name] = {"outputs": ref.size, "engines": engines}
    results["observations"] = {
        year: {
            "count": int(x.size),
            "min_c": round(float(x.min()), 2),
            "max_c": round(float(x.max()), 2),
            "above_30_c": int((x > 30).sum()),
        }
        for year, x in zip(("2013", "2014"), np.split(air, 2))
    }
    return results


with TemporaryDirectory() as tmp:
    report = run(Path(tmp))
Path(sys.argv[1] if len(sys.argv) > 1 else "benchmarks/results.json").write_text(
    json.dumps(report, indent=2, allow_nan=False) + "\n"
)
