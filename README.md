# climgrid-rs

Stream climate fields into area-weighted polygon panels with Rust, Arrow and Parquet. For two equal-area cells at 20 °C and 40 °C, the fraction above 35 °C is **0.5**. Thresholding their 30 °C mean would give zero. Climgrid evaluates the nonlinear function inside the overlap loop, before spatial reduction.

## Run the example

Use stable Rust with Cargo. The library and CLI need no GDAL, HDF5, ecCodes, C codec or system TLS installation.

```sh
cargo build --locked --release
target/release/climgrid examples/panel.json south.parquet
```

[The example](examples/panel.json) uses a three-frame NCEP air-temperature subset. It converts Kelvin to Celsius and measures the area above −29 °C in the [southern row](examples/regions.geojson). Two consecutive frames give 1 equivalent observation above threshold. The final one gives 2/3. Output must be a new file. Paths are relative to the working directory.

Supply cell **edges** in data order, a GeoJSON FeatureCollection with unique feature IDs, and one or two input descriptors. Use `{"format":"netcdf","path":"air.nc","variable":"air"}`, `{"format":"grib2","path":"air.grib2","variable":"*"}` or `{"format":"zarr","path":"https://host/cube.zarr/air"}`. A specific GRIB parameter name selects matching fields. Use `*` only for homogeneous streams.

| Metric | x | y | Parameters | Across a window |
|---|---|---|---|---|
| `mean` | field | — | — | mean |
| `exceed` | field | — | base, strict > | sum of area fractions |
| `gdd` | daily minimum | daily maximum | base, cap | degree-day sum |
| `cdd`, `hdd` | daily minimum | daily maximum | base | degree-day sum |
| `wet_bulb` | dry bulb | relative humidity (%) | — | mean °C |

Set `window` in frames (default 1). `temperature_offset` defaults to zero and leaves humidity unchanged. Output columns are `region`, `start`, `end` (zero-based half-open frame indices), `observations` (frames with valid support), nullable `value`, and `valid_area_sr` (mean contributing area in steradians across all frames in the window, including zero-area frames). Each frame is normalized by its finite overlap area. Missing frames contribute nothing, an entirely missing window yields null, and partial final windows are emitted.

### CSV and JSON

This example uses the same polygon to report daily sums of six-hourly area fractions above freezing for the first half of 2013.

```sh
python3 - <<'PY' > target/ncep.json
import json
print(json.dumps({
    "longitude_edges": [198.75 + i * 2.5 for i in range(54)],
    "latitude_edges": [76.25 - j * 2.5 for j in range(26)],
    "regions": "examples/regions.geojson",
    "x": {"format": "csv", "path": "data/air_201301.csv.gz",
          "columns": [f"{200 + i * 2.5:g}" for i in range(53)],
          "scale_factor": 0.01},
    "metric": "exceed", "base": 0, "window": 4, "temperature_offset": -273.15
}))
PY
target/release/climgrid target/ncep.json target/ncep.parquet
```

`Table::open` accepts `csv` with headers, `jsonl` objects or a `json` array of objects. A `.gz` suffix enables gzip. Selected columns are flattened in the specified order, then records are grouped into row-major planes. For one pixel per record use a single column. The reader rejects unknown columns, repeated selections, nonnumeric values and incomplete planes. Empty fields, NA, N/A, null and NaN are missing. Scale applies before the temperature offset. CSV and JSON Lines stream. A JSON array is loaded in memory.

## Library

```rust
use climgrid_core::{Grid, Metric, Sum};

fn main() -> anyhow::Result<()> {
    let src = Grid::new(vec![0., 1., 2.], vec![1., 0.])?;
    let dst = Grid::new(vec![0., 2.], vec![1., 0.])?;
    let weights = src.regrid(&dst);
    let mut out = [Sum::default()];
    weights.apply(&[20., 40.], &[], Metric::Exceed(35.), &mut out)?;
    assert_eq!(out[0].mean(), Some(0.5));
    Ok(())
}
```

Use `Grid::polygons` for regions or `Weights::from_rows` to import overlaps. `Panel::batches` sends each window to an Arrow RecordBatch callback. `Panel::parquet` writes Snappy-compressed row groups. Reuse the sparse plan and caller-owned output buffers across frames. For in-memory batches, `weights.apply_series(&x, &y, metric, &mut output, workers)` writes frame-major spatial means, with NaN for empty support. The two input fields occupy separate contiguous buffers. Pass an empty second slice for unpaired metrics.

## Methods

- **First-order conservative remap.** Treat each source value as constant on its cell. Intersect longitude and latitude intervals, then compute overlap in steradians as Δλ (sin φ₂ − sin φ₁). For matching complete domains, summing destination means times covered areas recovers the source integral. `Sum::weighted` retains the unnormalized integral.
- **Polygon support.** Clip exterior and interior rings against each candidate cell. Integrate −∮ sin φ dλ analytically along the clipped straight lon/lat segments and subtract holes. Longitudes are periodic. Supply continuous rings across the dateline, e.g. 179° to 181°.
- **Sinusoidal degree days.** Let m and a be the midpoint and half-range of daily extrema. For a crossing of k, θ = acos((k−m)/a) and D(k) = ((m−k)θ + a sin θ)/π. Below the threshold D is zero, above it D is m−k. CDD = D(base), HDD uses the reflected temperatures and base, and GDD = D(base) − D(cap). Saturated intervals are handled directly. A short series near θ = 0 avoids subtracting nearly equal terms.
- **Wet bulb.** The [Stull approximation](https://doi.org/10.1175/JAMC-D-11-0143.1) uses Celsius and percent RH at standard sea-level pressure. The kernel masks outside −20…50 °C and 5…99% RH. Accuracy degrades in cold, dry air.

## NCEP observations

[Source files and checksums](data/MANIFEST.md) cover the full xarray-data subset, 25 latitudes by 53 longitudes. Temperatures are reanalysis estimates at sigma 0.995. Each count represents one grid cell at one six-hour interval. Counts are unweighted, so they do not measure affected area.

| Year | Cell observations | Minimum °C | Maximum °C | Above 30 °C |
|---|---:|---:|---:|---:|
| 2013 | 1,934,500 | -52.15 | 42.64 | 8,472 |
| 2014 | 1,934,500 | -51.76 | 44.25 | 9,088 |

The separate ERCOT panel exercises tabular input and decimal consistency. Its upstream release could not be confirmed from the staged file. It is excluded from climate statistics and timings.

## Same-host benchmarks

[Recorded samples and checksums](benchmarks/results.json) on Apple M5 Max, 18 logical CPUs. Each kernel had 2 warmups and 9 timed runs. Medians are milliseconds. Speedup is reference time divided by Rust time. Each Clang comparison uses the same worker count as Rust. NumPy and SciPy use vectorized array operations.

| Kernel | Workers | Rust ms | Clang ms | NumPy ms | SciPy ms | vs Clang | vs NumPy | vs SciPy | Max abs. error vs NumPy (Rust / Clang) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Exceedance | 1 | 1.0297 | 1.2000 | 2.6223 | 7.5435 | 1.17× | 2.55× | 7.33× | 0 / 0 |
| Exceedance | 8 | 0.3110 | 0.3080 | 2.6223 | 7.5435 | 0.99× | 8.43× | 24.26× | 0 / 0 |
| GDD | 1 | 1.7465 | 1.7190 | 7.3733 | n/a | 0.98× | 4.22× | n/a | 1.07e-14 / 1.07e-14 |
| GDD | 8 | 0.4304 | 0.3740 | 7.3733 | n/a | 0.87× | 17.13× | n/a | 1.07e-14 / 1.07e-14 |
| Remap | 1 | 1.0916 | 1.1660 | 3.0626 | n/a | 1.07× | 2.81× | n/a | 1.78e-14 / 1.42e-14 |
| Remap | 8 | 0.2747 | 0.2580 | 3.0626 | n/a | 0.94× | 11.15× | n/a | 1.78e-14 / 1.42e-14 |

All engines agreed on the output checksums computed with `math.fsum`. SciPy CSR was measured only for exceedance and matched NumPy exactly. Rscript was absent from PATH. A ratio below 1 means the reference was faster.

| Kernel | Outputs | Sum of output values |
|---|---:|---:|
| Exceedance | 73,000 | 331.3207547169811 |
| GDD | 18,250 | 101868.06526382988 |
| Remap | 14,600 | 110940.74352218406 |

- **Exceedance** computes the area fraction above 30 °C in each latitude band at each of 2,920 times. Both native engines count finite cells and hits because the common area cancels.
- **GDD** uses the minimum and maximum of four samples per day over 730 days, with a 10 °C base and 30 °C cap. These sampled extrema can miss the actual daily extremes. Both engines apply the transform before averaging within each band.
- **Remap** uses five full-width destination bands with edges at 76.25, 65, 52.5, 40, 27.5 and 13.75°N. The four interior boundaries split source cells. The largest absolute Rust integral error over all frames was 1.42e-14 °C·sr.

Rust builds with native CPU targeting, optimization level 3, fat LTO and one codegen unit. Clang uses `-O3 -mcpu=native -ffp-contract=off -pthread` on this host. Timers include thread creation and joining. They exclude process startup, decoding, daily extrema construction, weight planning and file I/O. The benchmark does not measure polygon clipping, network latency, Parquet throughput or full CDO, xESMF or GDAL pipelines.

Run `./scripts/verify.sh` with stable Rust, rustfmt, Clippy, Clang and Python with NumPy and SciPy on a little-endian host. Set `PYTHON` to override interpreter selection. Verification uses local inputs and a loopback HTTP server, writes fresh results to `target/results.json` and leaves the published measurements unchanged. Set `CLIMGRID_TEST_HTTPS=1` for the optional public HTTPS check.

## Scope

- Rectilinear geographic grids on a sphere, valid non-overlapping MultiPolygon parts, no topology repair or reprojection. Pair sources by frame order. Check timestamps, units, levels and coordinates before processing. Shape and stream length are enforced.
- GRIB2 accepts regular lat/lon and regular Gaussian grids. Selected fields must keep their grid, parameter and fixed surfaces. Streams use consecutive messages up to 1 GiB, north-up decode, simple/complex, IEEE and PNG packing. JPEG2000 and CCSDS are disabled. NetCDF supports numeric [time, y, x] or [y, x] variables with CF masking and unpacking, including NetCDF4/HDF5 within the Rust decoder's filter support.
- Zarr v2 accepts C-order [time, y, x], float32/64, int8/16/32 and uint8/16, raw, gzip, zlib or Blosc, without separate filters. Absent chunks, numeric fill codes, CF missing values and values outside the packed valid range are masked before scaling. Direct array URLs support anonymous HTTP or HTTPS. Implement `Store` for authenticated transport. Decoded blocks are capped at 256 MiB or one plane, whichever is larger, plus chunk scratch. Deep chunks may be fetched repeatedly.
- The zero-allocation guarantee covers `Weights::apply`. Readers, geometry construction, Arrow batches and Parquet encoding allocate. See the [codebase ledger](docs/CODEBASE_LEDGER.md) for verification coverage.

MIT licensed. NCEP reanalysis data provided by NOAA PSL via xarray-data.
