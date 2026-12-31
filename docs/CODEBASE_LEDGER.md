# Codebase ledger

## Execution path

| File under `crates/` | Responsibility |
|---|---|
| `climgrid-core/src/input.rs` | `Frames` contract. GRIB2 message framing and field selection, NetCDF hyperslabs, Zarr metadata, object access, decompression, endian and fill handling. |
| `climgrid-core/src/geometry.rs` | Validated monotone edges, periodic interval intersection, ring clipping and spherical integration. CSR rows contain pixel indices and steradians. |
| `climgrid-core/src/lib.rs` | Single-sine integrals, wet bulb, threshold comparison and fused finite-area reduction. Contiguous equal-area rows reuse prefix sums for bit-exact counted weights. |
| `climgrid-core/src/panel.rs` | Lockstep field reads, offset conversion, spatial normalization and temporal reduction. One Arrow batch per window, optionally streamed into Parquet. |
| `climgrid-cli/src/main.rs` | JSON inputs, GeoJSON feature IDs, source dispatch and exclusive output creation. |

The plan is immutable after construction. For P source pixels, E overlaps and R regions, the compute pass uses O(E + R) time and O(R) caller-owned result space. The panel driver holds one or two P-element fields plus reader caches and encoder buffers. Input frames must already agree in spatial and temporal order.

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

`scripts/smoke.py` compares CLI output bytes for GRIB2, NetCDF4 and an HTTP Zarr store. The publication run also used `CLIMGRID_TEST_HTTPS=1` to fetch the same chunks over verified HTTPS from GitHub and compare the entire Parquet file. `scripts/fixtures.py` documents how to rebuild the checked-in test subset from the benchmark source. Only this optional encoding step uses ecCodes and netCDF4 Python packages.

`benchmarks/check.py` verifies the source digest, prepares identical binary inputs, invokes `kernel.rs` and `reference.c`, and rejects any byte mismatch against NumPy/SciPy before writing [results.json](../benchmarks/results.json). The benchmark uses a single regular-grid exceedance workload. Public-cloud throughput, rare packing templates and other metrics are outside its coverage.
