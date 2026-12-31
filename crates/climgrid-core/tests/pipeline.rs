use anyhow::Result;
use arrow_array::{Array, Float64Array, UInt64Array};
use climgrid_core::*;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use std::f64::consts::PI;

fn near(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-10, "{a} vs {b}")
}
#[test]
fn independent_encoders() -> Result<()> {
    let mut nc = Netcdf::open("tests/data/air.nc", "air")?;
    let mut grib = Grib::open("tests/data/air.grib2", "*")?;
    let mut z = Zarr::open(Location::new("tests/data/air.zarr"))?;
    for stream in [&mut nc as &mut dyn Frames, &mut grib, &mut z] {
        assert_eq!(stream.shape(), [2, 3]);
        let mut buf = [0.; 6];
        for expected in [
            [24120, 24250, 24350, 24380, 24450, 24470],
            [24210, 24270, 24310, 24360, 24410, 24420],
            [24230, 24220, 24230, 24460, 24439, 24400],
        ] {
            assert!(stream.next_into(&mut buf)?);
            for (x, v) in buf.iter().zip(expected) {
                assert!((x - v as f64 / 100.).abs() < 0.00003, "{buf:?}")
            }
        }
        assert!(!stream.next_into(&mut buf)?);
    }
    Ok(())
}
#[test]
fn global_conservation() -> Result<()> {
    let src = Grid::new(vec![0., 60., 180., 270., 360.], vec![90., 25., -90.])?;
    let dst = Grid::new(vec![-180., -40., 50., 180.], vec![-90., 0., 50., 90.])?;
    let x = [1., 2., 3., 4., 5., 6., 7., 8.];
    let mut out = [Sum::default(); 9];
    src.regrid(&dst).apply(&x, &[], Metric::Mean, &mut out)?;
    near(out.iter().map(|s| s.area).sum(), 4. * PI);
    let mut all = [Sum::default()];
    src.regrid(&Grid::new(vec![-180., 180.], vec![-90., 90.])?)
        .apply(&x, &[], Metric::Mean, &mut all)?;
    near(out.iter().map(|s| s.weighted).sum(), all[0].weighted);
    near(
        all[0].mean().unwrap(),
        (60. + 240. + 270. + 360.) / 360. + 2. * (1. + 25f64.to_radians().sin()),
    );
    Ok(())
}
fn rect(l: f64, h: f64) -> Vec<Point> {
    vec![[l, 0.], [h, 0.], [h, 1.], [l, 1.]]
}
#[test]
fn clipping_holes_wrap_and_jensen() -> Result<()> {
    let g = Grid::new(vec![0., 1., 359., 360.], vec![0., 1.])?;
    let w = g.polygons(&[
        vec![vec![rect(-1., 1.), rect(0.25, 0.75)]],
        vec![vec![rect(-1., 1.)]],
    ])?;
    let mut out = [Sum::default(); 2];
    w.apply(&[40., f64::NAN, 20.], &[], Metric::Exceed(35.), &mut out)?;
    near(out[0].mean().unwrap(), 1. / 3.);
    near(out[1].mean().unwrap(), 0.5);
    near(out[0].area, 1.5f64.to_radians() * 1f64.to_radians().sin());
    Ok(())
}
#[test]
fn nonlinear() {
    near(above(10., 30., 20.), 10. / PI);
    near(above(20., 20., 15.), 5.);
    near(Metric::Gdd(10., 30.).pixel(40., 40.), 20.);
    near(Metric::Hdd(18.).pixel(0., 10.), 13.);
    near(Metric::Cdd(18.).pixel(0., 10.), 0.);
    near(wet_bulb(30., 70.), 25.59566236334207);
    assert!(wet_bulb(30., 120.).is_nan() && above(4., 2., 0.).is_nan());
    for k in -20..45 {
        let k = k as f64;
        let reference = (0..100000)
            .map(|i| (16. + 13. * (2. * PI * i as f64 / 100000.).sin() - k).max(0.))
            .sum::<f64>()
            / 100000.;
        assert!((above(3., 29., k) - reference).abs() < 1e-8);
    }
}
#[test]
fn finite_support() -> Result<()> {
    let w = Weights::from_rows(8, [vec![], (0..8).map(|i| (i, 0.1)).collect()])?;
    let mut out = [Sum::default(); 2];
    w.apply(
        &[
            1.,
            2.,
            3.,
            4.,
            5.,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ],
        &[],
        Metric::Exceed(3.),
        &mut out,
    )?;
    assert!(out[0].mean().is_none());
    near(out[1].mean().unwrap(), 0.4);
    Ok(())
}
#[test]
fn parquet_roundtrip() -> Result<()> {
    let mut x = Netcdf::open("tests/data/air.nc", "air")?;
    let g = Grid::new(vec![0., 1., 2., 3.], vec![2., 1., 0.])?;
    let p = Panel {
        grid_shape: g.shape(),
        weights: g.polygons(&[vec![vec![rect(0., 3.)]], vec![vec![rect(4., 5.)]]])?,
        ids: vec!["south".into(), "outside".into()],
        metric: Metric::Exceed(-29.),
        temperature_offset: -273.15,
        window: 2,
    };
    let path = std::env::temp_dir().join(format!("climgrid-{}.parquet", std::process::id()));
    p.parquet(&mut x, None, std::fs::File::create_new(&path)?)?;
    let mut reader =
        ParquetRecordBatchReaderBuilder::try_new(std::fs::File::open(&path)?)?.build()?;
    std::fs::remove_file(path)?;
    let batch = reader.next().unwrap()?;
    assert_eq!(batch.num_rows(), 4);
    let values = batch
        .column(4)
        .as_any()
        .downcast_ref::<Float64Array>()
        .unwrap();
    near(values.value(0), 1.);
    near(values.value(2), 2. / 3.);
    assert!(values.is_null(1) && values.is_null(3));
    assert_eq!(
        batch
            .column(3)
            .as_any()
            .downcast_ref::<UInt64Array>()
            .unwrap()
            .values()
            .as_ref(),
        &[2, 0, 1, 0]
    );
    Ok(())
}

#[test]
fn paired_streams_and_short_read() -> Result<()> {
    let g = Grid::new(vec![0., 1., 2., 3.], vec![2., 1., 0.])?;
    let mut x = Netcdf::open("tests/data/air.nc", "air")?;
    let mut y = Zarr::open(Location::new("tests/data/air.zarr"))?;
    let p = Panel {
        grid_shape: g.shape(),
        weights: g.polygons(&[vec![vec![rect(0., 3.)]]])?,
        ids: vec!["row".into()],
        metric: Metric::Gdd(-30., -29.),
        temperature_offset: -273.15,
        window: 3,
    };
    let mut seen = false;
    p.batches(&mut x, Some(&mut y), |batch| {
        let values = batch
            .column(4)
            .as_any()
            .downcast_ref::<Float64Array>()
            .unwrap();
        near(
            values.value(0),
            (0.65 + 1. + 1. + 0.45 + 0.95 + 1. + 1. + 1. + 0.85) / 3.,
        );
        seen = true;
        Ok(())
    })?;
    assert!(seen);
    let mut x = Netcdf::open("tests/data/air.nc", "air")?;
    assert!(p.batches(&mut x, Some(&mut y), |_| Ok(())).is_err());
    Ok(())
}

#[test]
fn sloped_edge_integral() -> Result<()> {
    let grid = Grid::new(vec![0., 20., 60.], vec![0., 35., 60.])?;
    let w = grid.polygons(&[vec![vec![vec![[0., 0.], [60., 0.], [60., 60.]]]]])?;
    let mut sum = [Sum::default()];
    w.apply(&[1.; 4], &[], Metric::Mean, &mut sum)?;
    near(sum[0].area, 1. - 60f64.to_radians().cos());
    Ok(())
}
