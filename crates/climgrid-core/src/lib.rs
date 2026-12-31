//! Streaming climate panels on rectilinear longitude/latitude grids.
#![forbid(unsafe_code)]
mod geometry;
mod input;
mod panel;
use anyhow::{Result, ensure};
pub use geometry::*;
pub use input::*;
pub use panel::*;

/// Daily integral of max(T - base, 0) for a sinusoidal temperature cycle.
#[inline]
pub fn above(lo: f64, hi: f64, base: f64) -> f64 {
    if !lo.is_finite() || !hi.is_finite() || lo > hi || !base.is_finite() {
        return f64::NAN;
    }
    if hi <= base {
        return 0.;
    }
    let d = (lo + hi) * 0.5 - base;
    if lo >= base {
        return d;
    }
    let a = (hi - lo) * 0.5;
    let theta = (-d / a).clamp(-1., 1.).acos();
    (d * theta + a * theta.sin()) / std::f64::consts::PI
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
impl Metric {
    pub fn paired(self) -> bool {
        !matches!(self, Self::Mean | Self::Exceed(_))
    }
    #[inline]
    pub fn pixel(self, x: f64, y: f64) -> f64 {
        if !x.is_finite() {
            return f64::NAN;
        }
        match self {
            Self::Mean => x,
            Self::Exceed(k) => (x > k) as u8 as f64,
            Self::Cdd(k) => above(x, y, k),
            Self::Hdd(k) => above(-y, -x, -k),
            Self::Gdd(l, h) => above(x, y, l) - above(x, y, h),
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

impl Weights {
    /// Overwrite one accumulator per destination. Areas are steradians.
    pub fn apply(&self, x: &[f64], y: &[f64], metric: Metric, out: &mut [Sum]) -> Result<()> {
        ensure!(
            x.len() == self.size
                && (!metric.paired() || y.len() == self.size)
                && out.len() == self.len(),
            "incompatible buffer dimensions"
        );
        match metric {
            Metric::Gdd(l, h) => ensure!(
                l.is_finite() && h.is_finite() && l < h,
                "invalid GDD bounds"
            ),
            Metric::Exceed(k) | Metric::Cdd(k) | Metric::Hdd(k) => {
                ensure!(k.is_finite(), "invalid base")
            }
            _ => (),
        }
        // Dispatch once, outside the sparse gather loop.
        match metric {
            Metric::Mean => self.reduce(out, |i| x[i]),
            Metric::Exceed(k) => {
                for ((s, r), uniform) in out
                    .iter_mut()
                    .zip(self.offsets.windows(2))
                    .zip(&self.uniform)
                {
                    if let Some((first, prefix)) = uniform {
                        let mut valid = 0usize;
                        let mut hits = 0usize;
                        for &v in &x[*first..*first + prefix.len() - 1] {
                            valid += v.is_finite() as usize;
                            hits += ((v > k) & (v < f64::INFINITY)) as usize;
                        }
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
            Metric::Gdd(l, h) => self.reduce(out, |i| Metric::Gdd(l, h).pixel(x[i], y[i])),
            Metric::WetBulb => self.reduce(out, |i| wet_bulb(x[i], y[i])),
        }
        Ok(())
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
