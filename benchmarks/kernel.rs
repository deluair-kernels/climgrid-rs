use anyhow::Result;
use climgrid_core::{Metric, Sum, Weights};
use std::{env, fs, hint::black_box, time::Instant};
const NX: usize = 53;
const NY: usize = 25;
const N: usize = NX * NY;
fn main() -> Result<()> {
    let data = fs::read(env::args().nth(1).unwrap())?;
    let buf: Vec<_> = data
        .as_chunks::<8>()
        .0
        .iter()
        .map(|x| f64::from_le_bytes(*x))
        .collect();
    let (area, air) = buf.split_at(N);
    assert_eq!(air.len(), 2920 * N);
    let weights = Weights::from_rows(
        N,
        (0..NY).map(|j| (j * NX..(j + 1) * NX).map(|i| (i, area[i])).collect()),
    )?;
    let mut out = vec![0.; 2920 * NY];
    let mut sums = [Sum::default(); NY];
    for run in 0..11 {
        let start = Instant::now();
        for (plane, row) in black_box(air)
            .as_chunks::<N>()
            .0
            .iter()
            .zip(out.as_chunks_mut::<NY>().0)
        {
            weights.apply(plane, &[], Metric::Exceed(30.), &mut sums)?;
            for (v, s) in row.iter_mut().zip(&sums) {
                *v = s.mean().unwrap_or(f64::NAN)
            }
        }
        black_box(&out);
        let elapsed = start.elapsed().as_secs_f64();
        if run >= 2 {
            println!("{elapsed:.12}")
        }
    }
    fs::write(
        env::args().nth(2).unwrap(),
        out.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>(),
    )?;
    Ok(())
}
