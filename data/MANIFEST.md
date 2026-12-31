# Input provenance

Verified 2026-12-31. Counts exclude the header. SHA-256 covers the file bytes as committed.

| File | Rows | Columns | SHA-256 |
|---|---:|---:|---|
| air_201301.csv.gz | 18,100 | 55 | e82e3b2218d0daf6b6109d8a584e1012cd912a6cff43fcfcbf23ea5ebb2ba2d3 |
| air_201307.csv.gz | 18,400 | 55 | 98d3b8be78227f23698660fc123a990c5c2aea6c980e981c7087e2381e038ba7 |
| air_201401.csv.gz | 18,100 | 55 | bf0d00a0077adf32c137074e9cf4202be19bc28ed7d67a6f1403f755a3145b29 |
| air_201407.csv.gz | 18,400 | 55 | 673ed8516c1fe46b621e70668f91e6ef6346fb95904d1880c1c3f4a465aace9b |
| ercot_hourly_2025.csv | 8,760 | 6 | 7ff15391e0ea0ff50f24298d3a98f6972095cd49f5e2ae492b4737e8905de84b |

## Climate benchmark

VERIFIED against [air_temperature.nc](https://raw.githubusercontent.com/pydata/xarray-data/master/air_temperature.nc) from pydata/xarray-data, SHA-256
`c606b89c35970a2983b914b76df4adbb409003ef34aa7cfd7f582e41f307482b`.
NCEP reanalysis data provided by [NOAA PSL, Boulder, Colorado, USA](https://psl.noaa.gov/data/gridded/data.ncep.reanalysis.html).
The file identifies the field as sigma 0.995 air temperature. The time coordinate runs from 2013-01-01 00 through 2014-12-31 18 at six-hour intervals. The vintage is taken from that coordinate, not the year in the dataset title.

Each file starts in the month in its name and spans six months. Rows are ordered by elapsed hour since 2013-01-01 00, then latitude (75°N down to 15°N). The 53 remaining headers are longitudes (200°E through 330°E). Both axes step by 2.5°. Each integer is the original packed value in 0.01 K. Multiply by 0.01 and subtract 273.15 for °C. No interpolation or replication. To reproduce with NumPy and SciPy, run `python3 benchmarks/data.py /path/to/air_temperature.nc`. Compression versions can change compressed digests.

## Tabular ingestion

VERIFIED as a byte copy of the supplied public panel `/tmp/sota-data/ercot_hourly_2025.csv`. It spans 2025-01-01 00:00 through 2025-12-31 23:00 in the supplied `lst_timestamp` labels. Columns are hour index, timestamp, demand, wind, solar and combined variable renewable power (MW). The loader verifies hourly continuity and wind plus solar against the reported total using decimal arithmetic. COULD NOT CONFIRM the original distributor, release date or timezone conversion from the staged file. Use only for ingestion checks. No temperature, spatial attribution or climate inference is derived from this file.
