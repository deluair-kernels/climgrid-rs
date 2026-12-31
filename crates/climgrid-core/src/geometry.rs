use anyhow::{Result, ensure};
pub type Point = [f64; 2];
/// Exterior ring followed by holes. Use continuous longitudes across the dateline.
pub type Polygon = Vec<Vec<Point>>;
pub type Region = Vec<Polygon>;

#[derive(Debug)]
pub struct Grid {
    x: Vec<f64>,
    y: Vec<f64>,
}
fn bounds(a: f64, b: f64) -> (f64, f64) {
    (a.min(b), a.max(b))
}
impl Grid {
    pub fn new(x: Vec<f64>, y: Vec<f64>) -> Result<Self> {
        for a in [&x, &y] {
            ensure!(
                a.len() > 1
                    && a.iter().all(|v| v.is_finite())
                    && (a.windows(2).all(|p| p[0] < p[1]) || a.windows(2).all(|p| p[0] > p[1])),
                "expected strictly monotone finite edges"
            )
        }
        ensure!(
            y.iter().all(|v| v.abs() <= 90.)
                && x.iter().all(|v| v.abs() <= 720.)
                && (x[0] - x[x.len() - 1]).abs() <= 360.00000001,
            "invalid geographic bounds"
        );
        Ok(Self { x, y })
    }
    pub fn shape(&self) -> [usize; 2] {
        [self.y.len() - 1, self.x.len() - 1]
    }
    fn weights(&self) -> Weights {
        Weights {
            size: (self.x.len() - 1) * (self.y.len() - 1),
            uniform: vec![],
            runs: vec![],
            entries: vec![],
            offsets: vec![0],
        }
    }
    /// Factor the spherical overlap into independent longitude and latitude intervals.
    pub fn regrid(&self, dst: &Grid) -> Weights {
        let xs = overlaps(&self.x, &dst.x, true);
        let mut ys = overlaps(&self.y, &dst.y, false);
        // Visit source rows in destination traversal order so partial
        // boundary rows can be reused by consecutive latitude bands.
        if dst.y[0] > dst.y[1] {
            for row in &mut ys {
                row.reverse();
            }
        }
        let mut w = self.weights();
        for row in &ys {
            for col in &xs {
                for &(j, dy) in row {
                    for &(i, dx) in col {
                        w.entries.push((j * self.shape()[1] + i, dy * dx))
                    }
                }
                w.finish_row()
            }
        }
        w
    }
    pub fn polygons(&self, regions: &[Region]) -> Result<Weights> {
        let mut w = self.weights();
        let nx = self.shape()[1];
        for region in regions {
            ensure!(!region.is_empty(), "empty region");
            let start = w.entries.len();
            for polygon in region {
                ensure!(!polygon.is_empty(), "empty polygon");
                for ring in polygon {
                    ensure!(
                        ring.len() >= 3
                            && ring.iter().all(|p| p[0].abs() <= 720. && p[1].abs() <= 90.),
                        "invalid ring"
                    )
                }
                let extent = |k: usize| {
                    polygon[0]
                        .iter()
                        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), p| {
                            (l.min(p[k]), h.max(p[k]))
                        })
                };
                let (west, east) = extent(0);
                let (south, north) = extent(1);
                ensure!(
                    east - west <= 360.,
                    "polygon spans more than one revolution"
                );
                let mut a = Vec::new();
                let mut b = Vec::new();
                for shift in shifts(self.x[0], west) {
                    let columns: Vec<_> = self
                        .x
                        .windows(2)
                        .enumerate()
                        .filter_map(|(i, p)| {
                            let (l, h) = bounds(p[0] + shift, p[1] + shift);
                            (l < east && h > west).then_some((i, l, h))
                        })
                        .collect();
                    if columns.is_empty() {
                        continue;
                    }
                    for (j, p) in self.y.windows(2).enumerate() {
                        let (bottom, top) = bounds(p[0], p[1]);
                        if bottom >= north || top <= south {
                            continue;
                        }
                        for &(i, l, h) in &columns {
                            let mut area = 0.;
                            for (k, ring) in polygon.iter().enumerate() {
                                a.clear();
                                a.extend_from_slice(ring);
                                for (axis, edge, sign) in
                                    [(0, l, 1.), (0, h, -1.), (1, bottom, 1.), (1, top, -1.)]
                                {
                                    clip(&a, &mut b, axis, edge, sign);
                                    std::mem::swap(&mut a, &mut b);
                                }
                                let value = integral(&a, bottom).abs();
                                area += if k == 0 { value } else { -value };
                            }
                            ensure!(area >= -1e-13, "hole extends outside shell");
                            if area > 0. {
                                w.entries.push((j * nx + i, area))
                            }
                        }
                    }
                }
            }
            w.entries[start..].sort_unstable_by_key(|v| v.0);
            w.finish_row();
        }
        Ok(w)
    }
}
fn shifts(origin: f64, target: f64) -> impl Iterator<Item = f64> {
    let n = ((target - origin) / 360.).floor() as i32;
    (n - 1..=n + 2).map(|i| 360. * i as f64)
}
fn overlaps(src: &[f64], dst: &[f64], lon: bool) -> Vec<Vec<(usize, f64)>> {
    let mut result = vec![vec![]; dst.len() - 1];
    let mut cells: Vec<_> = src
        .windows(2)
        .enumerate()
        .map(|(i, p)| (bounds(p[0], p[1]), i))
        .collect();
    if src[0] > src[1] {
        cells.reverse()
    }
    for (out, p) in result.iter_mut().zip(dst.windows(2)) {
        let (a, b) = bounds(p[0], p[1]);
        for shift in shifts(src[0], a) {
            if !lon && shift != 0. {
                continue;
            }
            let first = cells.partition_point(|&((_, h), _)| h + shift <= a);
            for &((l, h), i) in &cells[first..] {
                if l + shift >= b {
                    break;
                }
                let u = a.max(l + shift);
                let v = b.min(h + shift);
                let span = (v - u).to_radians();
                let width = if lon {
                    span
                } else {
                    2. * ((v + u) * 0.5).to_radians().cos() * (span * 0.5).sin()
                };
                out.push((i, width))
            }
        }
    }
    result
}
fn clip(input: &[Point], out: &mut Vec<Point>, k: usize, e: f64, s: f64) {
    out.clear();
    let Some(&mut_start) = input.last() else {
        return;
    };
    let mut p = mut_start;
    for &q in input {
        let inside = (q[k] - e) * s >= 0.;
        if inside != ((p[k] - e) * s >= 0.) {
            let mut r = p;
            r[k] = e;
            r[1 - k] += (q[1 - k] - p[1 - k]) * ((e - p[k]) / (q[k] - p[k]));
            out.push(r);
        }
        if inside {
            out.push(q)
        }
        p = q;
    }
}
// Green's theorem: -integral sin(latitude) d(longitude), using the
// midpoint/sinc identity to avoid cancellation for nearly horizontal edges.
fn integral(ring: &[Point], origin: f64) -> f64 {
    if ring.len() < 3 {
        return 0.;
    }
    let mut p = ring[ring.len() - 1];
    let mut area = 0.;

    for &q in ring {
        let d = (q[1] - p[1]).to_radians() * 0.5;
        let mid = (q[1] + p[1]) * 0.5;
        let delta = 2.
            * ((mid + origin) * 0.5).to_radians().cos()
            * ((mid - origin) * 0.5).to_radians().sin();
        let correction = if d.abs() < 1e-4 {
            d * d * (d * d / 120. - 1. / 6.)
        } else {
            d.sin() / d - 1.
        };
        area += (p[0] - q[0]).to_radians() * (delta + mid.to_radians().sin() * correction);
        p = q;
    }
    area
}
#[derive(Debug)]
pub(crate) struct Run {
    pub cells: std::ops::Range<usize>,
    pub area: f64,
}
#[derive(Debug)]
pub struct Weights {
    pub(crate) runs: Vec<Vec<Run>>,
    pub(crate) uniform: Vec<Option<(usize, Vec<f64>)>>,
    pub(crate) size: usize,
    pub(crate) offsets: Vec<usize>,
    pub(crate) entries: Vec<(usize, f64)>,
}
impl Weights {
    // For a contiguous equal-area row, precompute sequential sums.
    // A count lookup then reproduces sequential addition exactly, even for
    // non-dyadic weights. Other metrics still need the original area.
    fn finish_row(&mut self) {
        let row = &self.entries[*self.offsets.last().unwrap()..];
        let start = row.first().and_then(|&(first, a)| {
            (row.len() >= 8
                && row
                    .iter()
                    .enumerate()
                    .all(|(k, &(i, w))| i == first + k && a == w))
            .then_some(first)
        });
        self.uniform.push(start.map(|i| {
            let mut sums = Vec::with_capacity(row.len() + 1);
            sums.push(0.);
            for &(_, w) in row {
                sums.push(sums.last().unwrap() + w)
            }
            (i, sums)
        }));
        // Compress repeated adjacent weights for conservative mean remaps.
        // Leave irregular rows on the original sparse path.
        let mut runs = Vec::new();
        if row.len() >= 8 {
            for span in row.chunk_by(|&(i, a), &(j, b)| i + 1 == j && a == b) {
                if runs.len() == row.len() / 8 {
                    runs = Vec::new();
                    break;
                }
                let (first, area) = span[0];
                runs.push(Run {
                    cells: first..first + span.len(),
                    area,
                });
            }
        }
        self.runs.push(runs);
        self.offsets.push(self.entries.len());
    }

    pub fn len(&self) -> usize {
        self.offsets.len() - 1
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Import precomputed overlap rows, validating once before reuse.
    pub fn from_rows(
        size: usize,
        rows: impl IntoIterator<Item = Vec<(usize, f64)>>,
    ) -> Result<Self> {
        ensure!(size > 0, "empty source grid");
        let mut w = Self {
            size,
            uniform: vec![],
            runs: vec![],
            offsets: vec![0],
            entries: vec![],
        };
        for row in rows {
            ensure!(
                row.iter()
                    .all(|&(i, a)| i < size && a.is_finite() && a > 0.),
                "invalid weight"
            );
            w.entries.extend(row);
            w.finish_row();
        }
        Ok(w)
    }
}
