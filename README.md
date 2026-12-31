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

Set `window` in frames (default 1). `temperature_offset` defaults to zero and leaves humidity unchanged. Output columns are `region`, `start`, `end` (zero-based half-open frame indices), `observations` (frames with valid support), and nullable `value`. Each frame is normalized by its finite overlap area. Missing frames contribute nothing, an entirely missing window yields null, and partial final windows are emitted.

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

Use `Grid::polygons` for regions or `Weights::from_rows` to import overlaps. `Panel::batches` sends each window to an Arrow RecordBatch callback. `Panel::parquet` writes Snappy-compressed row groups. Reuse the sparse plan and caller-owned output buffers across frames.

## Methods

- **First-order conservative remap.** Treat each source value as constant on its cell. Intersect longitude and latitude intervals, then compute overlap in steradians as Δλ (sin φ₂ − sin φ₁). For matching complete domains, summing destination means times covered areas recovers the source integral. `Sum::weighted` retains the unnormalized integral.
- **Polygon support.** Clip exterior and interior rings against each candidate cell. Integrate −∮ sin φ dλ analytically along the clipped straight lon/lat segments and subtract holes. Longitudes are periodic. Supply continuous rings across the dateline, e.g. 179° to 181°.
- **Sinusoidal degree days.** Let m and a be the midpoint and half-range of daily extrema. For a crossing of k, θ = acos((k−m)/a) and D(k) = ((m−k)θ + a sin θ)/π. Below the threshold D is zero, above it D is m−k. CDD = D(base), HDD uses the reflected temperatures and base, and GDD = D(base) − D(cap).
- **Wet bulb.** The [Stull approximation](https://doi.org/10.1175/JAMC-D-11-0143.1) uses Celsius and percent RH at standard sea-level pressure. The kernel masks outside −20…50 °C and 5…99% RH. Accuracy degrades in cold, dry air.

## Benchmark

Median in-process time on Apple M4 from [benchmarks/results.json](benchmarks/results.json).

| Implementation | Median (ms) | Rust speedup |
|---|---:|---:|
| Rust release | 1.574 | 1.00× |
| Clang -O3 | 2.172 | 1.38× |
| NumPy + SciPy | 25.305 | 16.07× |

The [measurement file](benchmarks/results.json) records all samples, compiler versions and output SHA-256 digests. The kernel computes the finite-area fraction above 30 °C for each latitude band in 2,920 × 25 × 53 NCEP observations from [xarray-data](https://github.com/pydata/xarray-data/blob/master/air_temperature.nc). Each implementation warms up twice and times nine in-process runs. All 73,000 doubles must agree byte for byte. Rust uses its contiguous equal-area fast path, Clang uses a general sparse loop, and NumPy/SciPy applies CSR weights per frame. These timings exclude startup, decoding, plan construction and output I/O. They do not predict irregular polygon or trigonometric throughput.

Run `scripts/verify.sh` with Rust (rustfmt and Clippy), Clang, curl, Python 3, NumPy and SciPy on a little-endian host. The first benchmark downloads the checksum-pinned NetCDF file into `target/`. Verification is local and regenerates the JSON. Set `CLIMGRID_TEST_HTTPS=1` to also compare the published Zarr subset over HTTPS.

## Scope

- Rectilinear geographic grids on a sphere, valid non-overlapping MultiPolygon parts, no topology repair or reprojection. Pair sources by frame order. Check timestamps, units, levels and coordinates before processing. Shape and stream length are enforced.
- GRIB2 streams use consecutive messages up to 1 GiB, north-up decode, simple/complex, IEEE and PNG packing. JPEG2000 and CCSDS are disabled. NetCDF supports numeric [time, y, x] or [y, x] variables with CF masking and unpacking, including NetCDF4/HDF5 within the Rust decoder's filter support.
- Zarr v2 accepts C-order [time, y, x], float32/64, int8/16/32 and uint8/16, raw, gzip, zlib or Blosc, without separate filters. Numeric fill values and absent chunks are treated as missing. Direct array URLs support anonymous HTTP or HTTPS. Implement `Store` for authenticated transport. Decoded blocks are capped at 256 MiB or one plane, whichever is larger, plus chunk scratch. Deep chunks may be fetched repeatedly.
- The zero-allocation guarantee covers `Weights::apply`. Readers, geometry construction, Arrow batches and Parquet encoding allocate. See the [codebase ledger](docs/CODEBASE_LEDGER.md) for verification coverage.

MIT licensed. NCEP reanalysis data provided by NOAA PSL via xarray-data.
