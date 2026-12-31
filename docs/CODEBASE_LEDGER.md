# Codebase ledger

## Execution path

| File under `crates/` | Responsibility |
|---|---|
| `climgrid-core/src/input.rs` | `Frames` contract. GRIB2 message framing and field selection, NetCDF hyperslabs, Zarr metadata, object access, decompression, endian and fill handling. |
| `climgrid-core/src/table.rs` | Named-column CSV and JSON Lines streams, JSON arrays, optional gzip, missing-value parsing and whole-plane validation. |
| `climgrid-core/src/geometry.rs` | Validated monotone edges, periodic interval intersection, ring clipping and spherical integration. CSR rows contain pixel indices and steradians. |
| `climgrid-core/src/lib.rs` | Single-sine integrals, wet bulb, threshold comparison and fused finite-area reduction. Single-plane exceedance uses sequential area prefixes. Batched means can cancel a common weight. Repeated equal weights in mean remaps use four-lane finite sums and reuse a shared boundary run. |
| `climgrid-core/src/panel.rs` | Lockstep field reads, offset conversion, spatial normalization and temporal reduction. One Arrow batch per window, optionally streamed into Parquet. |
| `climgrid-cli/src/main.rs` | JSON inputs, GeoJSON feature IDs, source dispatch and exclusive output creation. |

The plan is immutable after construction. For P source pixels, E overlaps and R regions, the compute pass uses O(E + R) time and O(R) caller-owned result space. The panel driver holds one or two P-element fields plus reader caches, window accumulators and encoder buffers. JSON array input additionally retains all records. The optional in-memory series API partitions contiguous frames between scoped workers. Input frames must already agree in spatial and temporal order.

## Local receipts

Run `scripts/verify.sh` at the root. Release tests live in `crates/climgrid-core/tests/pipeline.rs`.

| Test | Invariant |
|---|---|
| `independent_encoders` | All 18 values agree with independently encoded NCEP fields within 0.00003 K, including partial edge chunks and successive GRIB messages. |
| `global_conservation` | Descending latitude and shifted longitude preserve 4π steradians and the analytic field integral. |
| `clipping_holes_wrap_and_jensen` | A seam-crossing shell and a hole give the expected area and nonlinear fractions. |
| `sloped_edge_integral` | A triangle spanning multiple cells integrates to 1 − cos(π/3). |
| `nonlinear` | Compare single-sine exposures to 100,000-point quadrature at 65 thresholds. Check constant and capped cases, wet bulb and invalid inputs. |
| `finite_support` | Exclude NaN and both infinities. Empty rows have no mean. |
| `paired_streams_and_short_read` | Accumulate paired NetCDF/Zarr GDD and reject unequal stream lengths. |
| `parquet_roundtrip` | Read back Arrow values, partial windows, observation counts and null regions from the serialized file. |

## 2026-12-31 upgrade and verification

- **VERIFIED** on the 2013–2014 NCEP subset in [the manifest](../data/MANIFEST.md). All 3,869,000 table values matched the checksum-pinned NetCDF source after unpacking. The native reader and Python independently prepared byte-identical temperatures and four-sample daily extrema. Both read the staged ERCOT panel separately. Its upstream release could not be confirmed.
- **Fixed** the mismatch between real regular grids and the earlier imported-weight benchmark. Subtract longitude edges in degrees before converting to radians. Compute sine differences by the half-angle identity near the poles. The polygon integral uses an origin-relative difference and a small-angle sinc correction.
- **Fixed** GRIB selection across changed grid definitions, parameters and fixed surfaces. Projected and rotated grids are rejected. NetCDF reuses its slice selection. Zarr masks numeric fill and missing codes, including vectors, before scaling. Packed valid bounds apply before unpacking. Blosc scratch is reused per block.
- **Fixed** invalid bounds in direct pixel calls and empty panel streams. Panel IDs must be nonblank and unique. Window sums use compensated addition. The appended non-null `valid_area_sr` column divides summed valid steradians by all frames in the window. Missing frames contribute zero area. The exposure mean still divides by supported frames.
- **VERIFIED** with the eight release tests above. `scripts/smoke.py` compared Parquet bytes for the independent NetCDF4, GRIB2 and loopback HTTP Zarr fixtures and the corresponding CSV, JSON and JSON Lines records. `scripts/fixtures.py` is the optional binary fixture encoder. The prior HTTPS check remains opt-in.
- **VERIFIED** separately with DuckDB v2.0.1. The README CSV example produced 181 windows matching the corresponding rows of a 730-window native NetCDF run. Across all windows the maximum absolute errors against direct counts and analytic spherical area were 4.45e−16 or less in equivalent observations and 1.70e−17 or less in steradians.
- **VERIFIED** in [results.json](../benchmarks/results.json). `benchmarks/check.py` compares every output and its summed checksum with NumPy at absolute tolerance 1e−10, compares single-worker and eight-worker digests within each native engine, and independently checks the remapped integral in every frame. The timings include worker management. Raw inputs, extraction and daily extrema preparation are outside the timers. Local verification writes `target/results.json`.
- **Open limitations** on 2026-12-31. The host lacked Rscript. Eight-worker Rust trailed eight-worker Clang in the recorded run. The benchmark covers regular latitude bands and split-cell remaps. It does not measure irregular polygon throughput or remote object-store latency. The caller must align timestamps, coordinates and physical units. No regression model is estimated, so rank and covariance estimators have no role in these kernels.
