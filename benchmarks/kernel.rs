use anyhow::{Result, ensure};
use climgrid_core::{Frames, Grid, Metric, Table};
use std::{env, fs, hint::black_box, path::Path, time::Instant};

const NX: usize = 53;
const NY: usize = 25;
const N: usize = NX * NY;
const NT: usize = 2920;

fn main() -> Result<()> {
    let args: Vec<_> = env::args().collect();
    let dir = Path::new(&args[1]);
    // Check the staged nonspatial panel separately from all climate work.
    let mut power = Table::open(
        &args[2],
        "csv",
        [1, 4],
        ["demand_mw", "wind_mw", "solar_mw", "vre_mw"]
            .map(String::from)
            .to_vec(),
        1.,
    )?;
    let mut row = [0.; 4];
    let mut count = 0;
    while power.next_into(&mut row)? {
        ensure!(
            row.iter().all(|v| v.is_finite()) && (row[1] + row[2] - row[3]).abs() < 1e-10,
            "inconsistent power observation"
        );
        count += 1;
    }
    ensure!(count == 8760, "unexpected power panel length");
    let mut air = Vec::with_capacity(NT * N);
    let mut frame = [0.; N];
    for path in &args[3..] {
        let columns = (0..NX)
            .map(|i| (200. + i as f64 * 2.5).to_string())
            .collect();
        let mut table = Table::open(path, "csv", [NY, NX], columns, 0.01)?;
        while table.next_into(&mut frame)? {
            air.extend(frame.iter().map(|&x| x - 273.15));
        }
    }
    ensure!(air.len() == NT * N, "incomplete cube");
    let mut low = Vec::with_capacity(air.len() / 4);
    let mut high = Vec::with_capacity(air.len() / 4);
    for day in air.as_chunks::<{ 4 * N }>().0 {
        for i in 0..N {
            let (mut lo, mut hi) = (day[i], day[i]);
            for t in 1..4 {
                lo = lo.min(day[i + t * N]);
                hi = hi.max(day[i + t * N]);
            }
            low.push(lo);
            high.push(hi);
        }
    }
    let input = fs::read(dir.join("input.bin"))?;
    ensure!(
        input.len() == (air.len() + low.len() + high.len()) * 8
            && input
                .as_chunks::<8>()
                .0
                .iter()
                .zip(air.iter().chain(&low).chain(&high))
                .all(|(b, v)| *b == v.to_le_bytes()),
        "Rust and Python inputs differ"
    );
    let lat: Vec<_> = (0..=NY).map(|j| 76.25 - 2.5 * j as f64).collect();
    let src = Grid::new(
        (0..=NX).map(|i| 198.75 + 2.5 * i as f64).collect(),
        lat.clone(),
    )?;
    let dst = Grid::new(vec![198.75, 331.25], lat)?;
    let weights = src.regrid(&dst);
    let remap = src.regrid(&Grid::new(
        vec![198.75, 331.25],
        vec![76.25, 65., 52.5, 40., 27.5, 13.75],
    )?);
    for (name, metric, x, y, plan) in [
        (
            "exceed",
            Metric::Exceed(30.),
            air.as_slice(),
            &[][..],
            &weights,
        ),
        (
            "gdd",
            Metric::Gdd(10., 30.),
            low.as_slice(),
            high.as_slice(),
            &weights,
        ),
        ("remap", Metric::Mean, air.as_slice(), &[][..], &remap),
    ] {
        let mut out = vec![0.; x.len() / N * plan.len()];
        for workers in [1, 8] {
            for run in 0..11 {
                let start = Instant::now();
                plan.apply_series(black_box(x), black_box(y), metric, &mut out, workers)?;
                black_box(&out);
                let elapsed = start.elapsed().as_secs_f64();
                if run >= 2 {
                    println!("{name} {workers} {elapsed:.12}")
                }
            }
            fs::write(
                dir.join(format!("rust-{name}-{workers}.bin")),
                out.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<_>>(),
            )?;
        }
    }
    Ok(())
}
