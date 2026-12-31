"""Extract lossless half-year NCEP tables or validate the committed inputs."""

import csv
import gzip
import hashlib
import sys
from datetime import datetime, timedelta
from decimal import Decimal
from pathlib import Path

import numpy as np

URL = "https://raw.githubusercontent.com/pydata/xarray-data/master/air_temperature.nc"
SOURCE = "c606b89c35970a2983b914b76df4adbb409003ef34aa7cfd7f582e41f307482b"
ERCOT = Path("data/ercot_hourly_2025.csv")
DATES = [datetime(year, month, 1) for year in (2013, 2014) for month in (1, 7)]
ENDS = DATES[1:] + [datetime(2015, 1, 1)]
FILES = [Path(f"data/air_{d:%Y%m}.csv.gz") for d in DATES]
LAT = np.arange(75, 14, -2.5)
LON = np.arange(200, 331, 2.5)
HEADER = "hour,lat," + ",".join(f"{v:g}" for v in LON)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def extract(source):
    from scipy.io import netcdf_file

    assert sha(source) == SOURCE
    with netcdf_file(source, mmap=False) as f:
        v = f.variables
        assert np.array_equal(v["lat"][:], LAT) and np.array_equal(v["lon"][:], LON)
        assert v["time"].units == b"hours since 1800-01-01"
        start = (DATES[0] - datetime(1800, 1, 1)).days * 24
        assert np.array_equal(v["time"][:], start + 6 * np.arange(2920))
        assert v["air"].units == b"degK" and v["air"].scale_factor == 0.01
        packed = v["air"][:].astype("i4")
    for file, begin, end in zip(FILES, DATES, ENDS):
        lo = (begin - DATES[0]).days * 4
        hi = (end - DATES[0]).days * 4
        with (
            file.open("wb") as sink,
            gzip.GzipFile(filename="", fileobj=sink, mode="wb", mtime=0) as out,
        ):
            out.write((HEADER + "\n").encode())
            for t in range(lo, hi):
                for lat, row in zip(LAT, packed[t]):
                    out.write(
                        (
                            f"{t * 6},{lat:g},"
                            + ",".join(map(str, row.tolist()))
                            + "\n"
                        ).encode()
                    )
        print(file, (hi - lo) * 25, file.stat().st_size, sha(file))


def inputs():
    manifest = Path("data/MANIFEST.md").read_text()
    hashes = {p.name: sha(p) for p in [*FILES, ERCOT]}
    for name, digest in hashes.items():
        assert any(name in line and digest in line for line in manifest.splitlines()), (
            name
        )
    with ERCOT.open() as f:
        records = list(csv.DictReader(f))
    assert len(records) == 8760
    for i, r in enumerate(records):
        assert int(r["hour_idx"]) == i
        assert datetime.fromisoformat(r["lst_timestamp"]) == datetime(
            2025, 1, 1
        ) + timedelta(hours=i)
        assert Decimal(r["wind_mw"]) + Decimal(r["solar_mw"]) == Decimal(r["vre_mw"])
    parts = []
    for file, begin, end in zip(FILES, DATES, ENDS):
        with gzip.open(file, "rt") as f:
            assert f.readline().strip() == HEADER
            rows = np.loadtxt(f, delimiter=",").reshape(-1, 25, 55)
        first = (begin - DATES[0]).days * 24
        hours = first + np.arange(0, (end - begin).days * 24, 6)
        assert np.all(rows[:, :, 0] == hours[:, None])
        assert np.all(rows[:, :, 1] == LAT)
        parts.append(rows[:, :, 2:])
    return np.concatenate(parts) * 0.01 - 273.15, hashes


if __name__ == "__main__":
    extract(Path(sys.argv[1]))
