use anyhow::{Context, Result, bail, ensure};
use flate2::read::{GzDecoder, ZlibDecoder};
use grib_reader::{FixedSurface, GribFile, GridDefinition, Parameter};
use netcdf_reader::{NcFile, NcSliceInfo, NcSliceInfoElem};
use serde_json::Value;
use std::{
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
};

pub trait Frames {
    fn shape(&self) -> [usize; 2];
    /// Read the next row-major plane. False means clean EOF.
    fn next_into(&mut self, out: &mut [f64]) -> Result<bool>;
}
pub struct Netcdf {
    file: NcFile,
    name: String,
    t: u64,
    n: u64,
    shape: [usize; 2],
    slice: NcSliceInfo,
}
impl Netcdf {
    pub fn open(path: impl AsRef<Path>, name: &str) -> Result<Self> {
        let file = NcFile::open(path)?;
        let dims = file.variable(name)?.shape();
        let (n, y, x) = match dims[..] {
            [n, y, x] => (n, y, x),
            [y, x] => (1, y, x),
            _ => bail!("expected [time,] y,x"),
        };
        let mut selections = vec![];
        if dims.len() == 3 {
            selections.push(NcSliceInfoElem::Index(0))
        }
        for end in [y, x] {
            selections.push(NcSliceInfoElem::Slice {
                start: 0,
                end,
                step: 1,
            })
        }
        Ok(Self {
            file,
            name: name.into(),
            t: 0,
            n,
            shape: [y.try_into()?, x.try_into()?],
            slice: NcSliceInfo { selections },
        })
    }
}
impl Frames for Netcdf {
    fn shape(&self) -> [usize; 2] {
        self.shape
    }
    fn next_into(&mut self, out: &mut [f64]) -> Result<bool> {
        if self.t == self.n {
            return Ok(false);
        }
        if self.slice.selections.len() == 3 {
            self.slice.selections[0] = NcSliceInfoElem::Index(self.t);
        }
        let data = self
            .file
            .read_variable_slice_unpacked_masked(&self.name, &self.slice)?;
        ensure!(data.len() == out.len(), "NetCDF plane size mismatch");
        out.copy_from_slice(data.as_slice().context("non-contiguous plane")?);
        self.t += 1;
        Ok(true)
    }
}

type FieldIdentity = (
    GridDefinition,
    Parameter,
    Option<FixedSurface>,
    Option<FixedSurface>,
);
pub struct Grib {
    identity: Option<FieldIdentity>,
    input: BufReader<File>,
    field: String,
    file: Option<GribFile>,
    index: usize,
    shape: [usize; 2],
}
impl Grib {
    pub fn open(path: impl AsRef<Path>, field: &str) -> Result<Self> {
        let mut s = Self {
            identity: None,
            input: BufReader::new(File::open(path)?),
            field: field.into(),
            file: None,
            index: 0,
            shape: [0, 0],
        };
        ensure!(s.seek_field()?, "no matching GRIB field");
        Ok(s)
    }
    fn seek_field(&mut self) -> Result<bool> {
        loop {
            if let Some(file) = &self.file {
                while self.index < file.message_count() {
                    let msg = file.message(self.index)?;
                    if self.field == "*" || msg.parameter_name() == self.field {
                        let grid = msg.grid_definition();
                        ensure!(
                            matches!(
                                grid,
                                GridDefinition::LatLon(_) | GridDefinition::RegularGaussian(_)
                            ),
                            "expected rectilinear geographic GRIB grid"
                        );
                        let product = msg.product_definition();
                        let first = product.and_then(|p| p.first_surface());
                        let second = product.and_then(|p| p.second_surface());
                        if let Some((g, param, lo, hi)) = &self.identity {
                            ensure!(
                                grid == g
                                    && param == msg.parameter()
                                    && lo.as_ref() == first
                                    && hi.as_ref() == second,
                                "GRIB grid, parameter or level changed"
                            );
                        } else {
                            self.identity = Some((
                                grid.clone(),
                                msg.parameter().clone(),
                                first.cloned(),
                                second.cloned(),
                            ));
                            let (nx, ny) = msg.grid_shape();
                            self.shape = [ny, nx];
                        }
                        return Ok(true);
                    }
                    self.index += 1;
                }
            }
            if self.input.fill_buf()?.is_empty() {
                return Ok(false);
            }
            let mut header = [0; 16];
            self.input.read_exact(&mut header)?;
            ensure!(
                &header[..4] == b"GRIB" && header[7] == 2,
                "expected GRIB edition 2"
            );
            let n = u64::from_be_bytes(header[8..].try_into()?);
            ensure!(
                (20..=1 << 30).contains(&n),
                "invalid or oversized GRIB message"
            );
            let mut bytes = header.to_vec();
            self.input.by_ref().take(n - 16).read_to_end(&mut bytes)?;
            ensure!(bytes.len() as u64 == n, "truncated GRIB message");
            self.file = Some(GribFile::from_bytes(bytes)?);
            self.index = 0;
        }
    }
}
impl Frames for Grib {
    fn shape(&self) -> [usize; 2] {
        self.shape
    }
    fn next_into(&mut self, out: &mut [f64]) -> Result<bool> {
        if !self.seek_field()? {
            return Ok(false);
        }
        self.file
            .as_ref()
            .unwrap()
            .message(self.index)?
            .decode_into_north_up(out)?;
        self.index += 1;
        Ok(true)
    }
}

pub trait Store {
    /// None denotes an absent object only. Propagate transport and permission errors.
    fn get(&self, key: &str) -> Result<Option<Vec<u8>>>;
}
pub struct Location {
    root: String,
    http: Option<ureq::Agent>,
}
impl Location {
    pub fn new(root: &str) -> Self {
        let http = (root.starts_with("https://") || root.starts_with("http://")).then(|| {
            ureq::Agent::config_builder()
                .timeout_global(Some(std::time::Duration::from_secs(120)))
                .tls_config(
                    ureq::tls::TlsConfig::builder()
                        .unversioned_rustls_crypto_provider(
                            oxitls_rustcrypto_provider::provider().into(),
                        )
                        .build(),
                )
                .build()
                .new_agent()
        });
        Self {
            root: root.trim_end_matches('/').into(),
            http,
        }
    }
}
impl Store for Location {
    fn get(&self, key: &str) -> Result<Option<Vec<u8>>> {
        let path = format!("{}/{key}", self.root);
        if let Some(agent) = &self.http {
            match agent.get(&path).call() {
                Ok(mut response) => Ok(Some(
                    response
                        .body_mut()
                        .with_config()
                        .limit(1 << 30)
                        .read_to_vec()?,
                )),
                Err(ureq::Error::StatusCode(404)) => Ok(None),
                Err(e) => Err(e.into()),
            }
        } else {
            match std::fs::read(path) {
                Ok(v) => Ok(Some(v)),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(None),
                Err(e) => Err(e.into()),
            }
        }
    }
}
pub struct Zarr<S> {
    store: S,
    shape: [usize; 3],
    chunk: [usize; 3],
    dtype: String,
    codec: String,
    sep: String,
    missing: Vec<f64>,
    range: [f64; 2],
    scale: f64,
    offset: f64,
    t: usize,
    block: Vec<f64>,
    block_start: usize,
}
fn dims(v: &Value) -> Result<[usize; 3]> {
    let d: Vec<usize> = serde_json::from_value(v.clone())?;
    ensure!(
        d.len() == 3 && d.iter().all(|&n| n > 0),
        "expected positive [time,y,x]"
    );
    Ok([d[0], d[1], d[2]])
}
fn count(d: &[usize]) -> Result<usize> {
    d.iter()
        .try_fold(1usize, |n, &x| n.checked_mul(x))
        .context("dimension overflow")
}
impl<S: Store> Zarr<S> {
    pub fn open(store: S) -> Result<Self> {
        let v: Value = serde_json::from_slice(&store.get(".zarray")?.context("missing .zarray")?)?;
        ensure!(
            v["zarr_format"] == 2
                && v["order"] == "C"
                && (v["filters"].is_null() || v["filters"] == serde_json::json!([])),
            "expected unfiltered C-order Zarr v2"
        );
        let shape = dims(&v["shape"])?;
        let chunk = dims(&v["chunks"])?;
        let dtype = v["dtype"].as_str().context("dtype")?.to_owned();
        ensure!(
            matches!(
                dtype.as_str(),
                "<f4"
                    | ">f4"
                    | "<f8"
                    | ">f8"
                    | "<i2"
                    | ">i2"
                    | "<i4"
                    | ">i4"
                    | "<u2"
                    | ">u2"
                    | "|u1"
                    | "|i1"
            ),
            "unsupported dtype"
        );
        let codec = if v["compressor"].is_null() {
            "raw"
        } else {
            v["compressor"]["id"].as_str().context("compressor id")?
        };
        ensure!(
            matches!(codec, "raw" | "gzip" | "zlib" | "blosc"),
            "unsupported compressor"
        );
        let sep = v["dimension_separator"].as_str().unwrap_or(".");
        ensure!(matches!(sep, "." | "/"), "bad separator");
        let attrs: Value = match store.get(".zattrs")? {
            Some(b) => serde_json::from_slice(&b)?,
            None => Value::Null,
        };
        let packed = |v: &Value| -> Result<f64> {
            let n = v.as_f64().context("expected numeric packed attribute")?;
            Ok(if dtype.ends_with("f4") {
                n as f32 as f64
            } else {
                n
            })
        };
        let mut missing = Vec::new();
        for v in [
            &v["fill_value"],
            &attrs["_FillValue"],
            &attrs["missing_value"],
        ] {
            let values = v.as_array().map_or(std::slice::from_ref(v), Vec::as_slice);
            for code in values {
                if !code.is_null()
                    && !matches!(code.as_str(), Some("NaN" | "Infinity" | "-Infinity"))
                {
                    missing.push(packed(code)?);
                }
            }
        }
        let range = if let Some(v) = attrs.get("valid_range") {
            ensure!(
                v.as_array().is_some_and(|a| a.len() == 2),
                "bad valid_range"
            );
            [packed(&v[0])?, packed(&v[1])?]
        } else {
            [
                attrs
                    .get("valid_min")
                    .map(packed)
                    .transpose()?
                    .unwrap_or(f64::NEG_INFINITY),
                attrs
                    .get("valid_max")
                    .map(packed)
                    .transpose()?
                    .unwrap_or(f64::INFINITY),
            ]
        };
        ensure!(range[0] <= range[1], "reversed valid range");
        let scale = attrs
            .get("scale_factor")
            .map(|v| v.as_f64().context("bad scale_factor"))
            .transpose()?
            .unwrap_or(1.);
        let offset = attrs
            .get("add_offset")
            .map(|v| v.as_f64().context("bad add_offset"))
            .transpose()?
            .unwrap_or(0.);
        ensure!(count(&chunk)? <= 1 << 27, "chunk exceeds safety limit");
        count(&shape)?;
        Ok(Self {
            store,
            shape,
            chunk,
            dtype,
            codec: codec.into(),
            sep: sep.into(),
            missing,
            range,
            scale,
            offset,
            t: 0,
            block: vec![],
            block_start: 0,
        })
    }
    fn load(&mut self) -> Result<()> {
        let [nt, ny, nx] = self.shape;
        let [ct, cy, cx] = self.chunk;
        // Cap the decoded cache at 256 MiB or one plane. A very deep time
        // chunk is fetched again for each sub-block instead of retaining the cube.
        let skip = self.t % ct;
        let limit = ((1usize << 25) / (ny * nx)).max(1);
        let times = (ct - skip).min(nt - self.t).min(limit);
        let n = count(&[times, ny, nx])?;
        self.block.clear();
        self.block.try_reserve_exact(n)?;
        self.block.resize(n, f64::NAN);
        let width = (self.dtype.as_bytes()[2] - b'0') as usize;
        let len = count(&self.chunk)? * width;
        let mut raw = Vec::new();
        let mut scratch = blosc_decode::Scratch::new();
        for j in (0..ny).step_by(cy) {
            for i in (0..nx).step_by(cx) {
                let key = format!(
                    "{}{}{}{}{}",
                    self.t / ct,
                    self.sep,
                    j / cy,
                    self.sep,
                    i / cx
                );
                let Some(bytes) = self.store.get(&key)? else {
                    continue;
                };
                raw.clear();
                match self.codec.as_str() {
                    "raw" => raw = bytes,
                    "blosc" => {
                        raw.resize(len, 0);
                        ensure!(
                            scratch.decompress_into(&bytes, &mut raw)? == len,
                            "bad Blosc size"
                        )
                    }
                    "gzip" => {
                        GzDecoder::new(&bytes[..])
                            .take(len as u64 + 1)
                            .read_to_end(&mut raw)?;
                    }
                    _ => {
                        ZlibDecoder::new(&bytes[..])
                            .take(len as u64 + 1)
                            .read_to_end(&mut raw)?;
                    }
                }
                ensure!(raw.len() == len, "wrong decoded size for chunk {key}");
                for t in 0..times {
                    for y in 0..cy.min(ny - j) {
                        let start = (((t + skip) * cy + y) * cx) * width;
                        let dest = (t * ny + j + y) * nx + i;
                        for (out, b) in self.block[dest..dest + cx.min(nx - i)]
                            .iter_mut()
                            .zip(raw[start..].chunks_exact(width))
                        {
                            let mut buf = [0; 8];
                            buf[..width].copy_from_slice(b);
                            if self.dtype.starts_with('>') {
                                buf[..width].reverse()
                            }
                            let bits = u64::from_le_bytes(buf);
                            let x = match &self.dtype[1..] {
                                "f4" => f32::from_bits(bits as u32) as f64,
                                "f8" => f64::from_bits(bits),
                                "i2" => bits as i16 as f64,
                                "i4" => bits as i32 as f64,
                                "i1" => bits as i8 as f64,
                                _ => bits as f64,
                            };
                            if x.is_finite()
                                && x >= self.range[0]
                                && x <= self.range[1]
                                && !self.missing.contains(&x)
                            {
                                *out = x * self.scale + self.offset
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }
}
impl<S: Store> Frames for Zarr<S> {
    fn shape(&self) -> [usize; 2] {
        [self.shape[1], self.shape[2]]
    }
    fn next_into(&mut self, out: &mut [f64]) -> Result<bool> {
        if self.t == self.shape[0] {
            return Ok(false);
        }
        ensure!(out.len() == count(&self.shape[1..])?, "wrong plane size");
        if (self.t - self.block_start) * out.len() >= self.block.len() {
            self.block.clear();
            if let Err(e) = self.load() {
                self.block.clear();
                return Err(e);
            }
            self.block_start = self.t;
        }
        let k = self.t - self.block_start;
        out.copy_from_slice(&self.block[k * out.len()..(k + 1) * out.len()]);
        self.t += 1;
        Ok(true)
    }
}
