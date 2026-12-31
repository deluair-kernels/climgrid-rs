//! Streaming climate panels on rectilinear longitude/latitude grids.
#![forbid(unsafe_code)]
mod geometry;
mod input;
mod panel;
mod table;
use anyhow::{Result, ensure};
pub use geometry::*;
pub use input::*;
pub use panel::*;
pub use table::Table;

/// Daily integral of max(T - base, 0) for a sinusoidal temperature cycle.
#[inline]
pub fn above(lo: f64, hi: f64, base: f64) -> f64 {
    if !lo.is_finite() || !hi.is_finite() || lo > hi || !base.is_finite() {
        return f64::NAN;
    }
    if hi <= base {
        return 0.;
    }
    let d = (lo * 0.5 + hi * 0.5) - base;
    if lo >= base {
        return d;
    }
    crossing(lo, hi, base)
}

#[inline]
fn crossing(lo: f64, hi: f64, base: f64) -> f64 {
    let d = (lo * 0.5 + hi * 0.5) - base;
    let a = (hi * 0.5) - (lo * 0.5);
    let theta = (-d / a).clamp(-1., 1.).acos();
    let arc = if theta < 1e-3 {
        let t2 = theta * theta;
        a * theta * t2 * (1. / 3. + t2 * (t2 / 840. - 1. / 30.))
    } else {
        d * theta + ((hi - base) * (base - lo)).sqrt()
    };
    arc / std::f64::consts::PI
}

/// Stull (2011) approximation in degrees Celsius, RH in percent.
pub fn wet_bulb(t: f64, rh: f64) -> f64 {
    if !(-20.0..=50.).contains(&t) || !(5.0..=99.).contains(&rh) {
        return f64::NAN;
    }
    t * (0.151977 * (rh + 8.313659).sqrt()).atan() + (t + rh).atan() - (rh - 1.676331).atan()
        + 0.00391838 * rh * rh.sqrt() * (0.023101 * rh).atan()
        - 4.686035
}

#[derive(Clone, Copy, Debug)]
pub enum Metric {
    Mean,
    Exceed(f64),
    Cdd(f64),
    Hdd(f64),
    Gdd(f64, f64),
    WetBulb,
}
#[inline]
fn gdd(x: f64, y: f64, base: f64, cap: f64) -> f64 {
    if !x.is_finite() || !y.is_finite() || y < x {
        f64::NAN
    } else {
        valid_gdd(x, y, base, cap)
    }
}

#[inline(always)]
fn valid_gdd(x: f64, y: f64, base: f64, cap: f64) -> f64 {
    if y <= base {
        0.
    } else if x >= cap {
        cap - base
    } else if y <= cap {
        if x >= base {
            x * 0.5 + y * 0.5 - base
        } else {
            crossing(x, y, base)
        }
    } else if x >= base {
        (cap - base) - crossing(-y, -x, -cap)
    } else {
        crossing(x, y, base) - crossing(x, y, cap)
    }
}

impl Metric {
    pub fn valid(self) -> bool {
        match self {
            Self::Gdd(l, h) => l.is_finite() && h.is_finite() && l < h,
            Self::Exceed(k) | Self::Cdd(k) | Self::Hdd(k) => k.is_finite(),
            _ => true,
        }
    }
    pub fn paired(self) -> bool {
        !matches!(self, Self::Mean | Self::Exceed(_))
    }
    #[inline]
    pub fn pixel(self, x: f64, y: f64) -> f64 {
        if !self.valid() || !x.is_finite() {
            return f64::NAN;
        }
        match self {
            Self::Mean => x,
            Self::Exceed(k) => (x > k) as u8 as f64,
            Self::Cdd(k) => above(x, y, k),
            Self::Hdd(k) => above(-y, -x, -k),
            Self::Gdd(l, h) => gdd(x, y, l, h),
            Self::WetBulb => wet_bulb(x, y),
        }
    }
}
#[derive(Default, Clone, Copy, Debug)]
pub struct Sum {
    pub weighted: f64,
    pub area: f64,
}
impl Sum {
    pub fn mean(self) -> Option<f64> {
        (self.area > 0.).then_some(self.weighted / self.area)
    }
}

#[inline]
fn finite_sum(row: &[f64]) -> (f64, usize) {
    let (blocks, tail) = row.as_chunks::<4>();
    let mut sums = [0.; 4];
    let mut counts = [0usize; 4];
    for block in blocks {
        for i in 0..4 {
            let v = block[i];
            let valid = v.abs() <= f64::MAX;
            counts[i] += valid as usize;
            sums[i] += if valid { v } else { 0. };
        }
    }
    let mut total = (sums[0] + sums[1]) + (sums[2] + sums[3]);
    let mut count = counts.iter().sum::<usize>();
    for &v in tail {
        if v.is_finite() {
            total += v;
            count += 1;
        }
    }
    (total, count)
}

#[inline]
fn exceed_counts(x: &[f64], k: f64) -> (usize, usize) {
    let mut valid = 0;
    let mut hits = 0;
    for &v in x {
        valid += (v.abs() <= f64::MAX) as usize;
        hits += ((v > k) & (v < f64::INFINITY)) as usize;
    }
    (valid, hits)
}

#[inline]
fn band_gdd(low: &[f64], high: &[f64], base: f64, cap: f64) -> f64 {
    let mut sum = 0.;
    let mut valid = 0;
    for (&lo, &hi) in low.iter().zip(high) {
        if (lo <= hi) & (lo > f64::NEG_INFINITY) & (hi < f64::INFINITY) {
            valid += 1;
            sum += valid_gdd(lo, hi, base, cap);
        }
    }
    sum / valid as f64
}

impl Weights {
    /// Overwrite one accumulator per destination. Areas are steradians.
    pub fn apply(&self, x: &[f64], y: &[f64], metric: Metric, out: &mut [Sum]) -> Result<()> {
        ensure!(
            x.len() == self.size
                && (!metric.paired() || y.len() == self.size)
                && out.len() == self.len(),
            "incompatible buffer dimensions"
        );
        ensure!(metric.valid(), "invalid metric parameters");
        // Dispatch once, outside the sparse gather loop.
        match metric {
            Metric::Mean => {
                let mut last = 0..0;
                let mut partial = (0., 0);
                for ((s, r), runs) in out.iter_mut().zip(self.offsets.windows(2)).zip(&self.runs) {
                    let mut sum = Sum::default();
                    if runs.is_empty() {
                        for &(i, w) in &self.entries[r[0]..r[1]] {
                            if x[i].is_finite() {
                                sum.weighted += w * x[i];
                                sum.area += w;
                            }
                        }
                    } else {
                        for run in runs {
                            if last != run.cells {
                                last = run.cells.clone();
                                partial = finite_sum(&x[last.clone()]);
                            }
                            let (total, valid) = partial;
                            sum.weighted += total * run.area;
                            sum.area += valid as f64 * run.area;
                        }
                    }
                    *s = sum;
                }
            }
            Metric::Exceed(k) => {
                for ((s, r), uniform) in out
                    .iter_mut()
                    .zip(self.offsets.windows(2))
                    .zip(&self.uniform)
                {
                    if let Some((first, prefix)) = uniform {
                        let (valid, hits) = exceed_counts(&x[*first..*first + prefix.len() - 1], k);
                        *s = Sum {
                            area: prefix[valid],
                            weighted: prefix[hits],
                        };
                    } else {
                        let mut sum = Sum::default();
                        for &(i, w) in &self.entries[r[0]..r[1]] {
                            let v = x[i];
                            if v.is_finite() {
                                sum.area += w;
                                if v > k {
                                    sum.weighted += w
                                }
                            }
                        }
                        *s = sum;
                    }
                }
            }
            Metric::Cdd(k) => self.reduce(out, |i| above(x[i], y[i], k)),
            Metric::Hdd(k) => self.reduce(out, |i| above(-y[i], -x[i], -k)),
            Metric::Gdd(l, h) => self.reduce(out, |i| gdd(x[i], y[i], l, h)),
            Metric::WetBulb => self.reduce(out, |i| wet_bulb(x[i], y[i])),
        }
        Ok(())
    }
    /// Process independent row-major planes. One scratch row per worker, no
    /// synchronization during reduction. Output is frame-major, NaN for no support.
    pub fn apply_series(
        &self,
        x: &[f64],
        y: &[f64],
        metric: Metric,
        out: &mut [f64],
        workers: usize,
    ) -> Result<()> {
        ensure!(
            workers > 0
                && !self.is_empty()
                && self.size > 0
                && metric.valid()
                && x.len().is_multiple_of(self.size)
                && (!metric.paired() || y.len() == x.len()),
            "invalid series or worker count"
        );
        let n = x.len() / self.size;
        ensure!(
            n.checked_mul(self.len()) == Some(out.len()),
            "wrong series output length"
        );
        if n == 0 {
            return Ok(());
        }
        let workers = workers.min(n);
        let block = n.div_ceil(workers);
        // For complete contiguous bands, cancel the common area before
        // reduction. No CSR gathers or temporary sums are needed here.
        let width = self.size / self.len();
        let bands = width > 0
            && self.size.is_multiple_of(self.len())
            && self.uniform.iter().enumerate().all(|(i, row)| {
                row.as_ref()
                    .is_some_and(|(j, w)| *j == i * width && w.len() == width + 1)
            });
        let run = |start: usize, dest: &mut [f64]| -> Result<()> {
            if bands {
                let offset = start * self.size;
                let rows = x[offset..].chunks_exact(width);
                match metric {
                    Metric::Exceed(k) => {
                        for (z, row) in dest.iter_mut().zip(rows) {
                            let (valid, hits) = exceed_counts(row, k);
                            *z = hits as f64 / valid as f64;
                        }
                        return Ok(());
                    }
                    Metric::Gdd(base, cap) => {
                        for ((z, lo), hi) in dest
                            .iter_mut()
                            .zip(rows)
                            .zip(y[offset..].chunks_exact(width))
                        {
                            *z = band_gdd(lo, hi, base, cap);
                        }
                        return Ok(());
                    }
                    _ => (),
                }
            }
            let mut sums = vec![Sum::default(); self.len()];
            for (frame, row) in dest.chunks_exact_mut(self.len()).enumerate() {
                let offset = (start + frame) * self.size;
                let range = offset..offset + self.size;
                let secondary = if metric.paired() {
                    &y[range.clone()]
                } else {
                    &[]
                };
                self.apply(&x[range], secondary, metric, &mut sums)?;
                for (v, s) in row.iter_mut().zip(&sums) {
                    *v = s.mean().unwrap_or(f64::NAN);
                }
            }
            Ok(())
        };
        if workers == 1 {
            return run(0, out);
        }
        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(workers - 1);
            let (first, rest) = out.split_at_mut(block * self.len());
            for (i, chunk) in rest.chunks_mut(block * self.len()).enumerate() {
                handles.push(scope.spawn(move || run((i + 1) * block, chunk)));
            }
            run(0, first)?;
            for handle in handles {
                handle
                    .join()
                    .map_err(|_| anyhow::anyhow!("series worker panicked"))??;
            }
            Ok(())
        })
    }

    fn reduce(&self, out: &mut [Sum], f: impl Fn(usize) -> f64) {
        for (s, r) in out.iter_mut().zip(self.offsets.windows(2)) {
            let mut sum = Sum::default();
            for &(i, w) in &self.entries[r[0]..r[1]] {
                let z = f(i);
                if z.is_finite() {
                    sum.weighted += w * z;
                    sum.area += w
                }
            }
            *s = sum;
        }
    }
}
