use anyhow::{Context, Result, bail, ensure};
use climgrid_core::*;
use serde_json::{Value, from_value};
use std::{env, fs};
fn string<'a>(v: &'a Value, key: &str) -> Result<&'a str> {
    v[key]
        .as_str()
        .with_context(|| format!("expected string {key}"))
}
fn source(v: &Value, shape: [usize; 2]) -> Result<Box<dyn Frames>> {
    let path = string(v, "path")?;
    Ok(match string(v, "format")? {
        "netcdf" => Box::new(Netcdf::open(path, string(v, "variable")?)?),
        "grib2" => Box::new(Grib::open(path, string(v, "variable")?)?),
        "zarr" => Box::new(Zarr::open(Location::new(path))?),
        format @ ("csv" | "json" | "jsonl") => Box::new(Table::open(
            path,
            format,
            shape,
            from_value(v["columns"].clone())?,
            from_value(v.get("scale_factor").cloned().unwrap_or(1.into()))?,
        )?),
        _ => bail!("expected netcdf, grib2, zarr, csv, json or jsonl"),
    })
}
fn main() -> Result<()> {
    let args: Vec<_> = env::args().collect();
    ensure!(
        args.len() == 3,
        "usage: climgrid CONFIG.json OUTPUT.parquet"
    );
    let v: Value = serde_json::from_slice(&fs::read(&args[1])?)?;
    let grid = Grid::new(
        from_value(v["longitude_edges"].clone())?,
        from_value(v["latitude_edges"].clone())?,
    )?;
    let base = || v["base"].as_f64().context("missing base");
    let metric = match string(&v, "metric")? {
        "mean" => Metric::Mean,
        "exceed" => Metric::Exceed(base()?),
        "gdd" => Metric::Gdd(base()?, v["cap"].as_f64().context("missing cap")?),
        "cdd" => Metric::Cdd(base()?),
        "hdd" => Metric::Hdd(base()?),
        "wet_bulb" => Metric::WetBulb,
        _ => bail!("unknown metric"),
    };
    let geo: Value = serde_json::from_slice(&fs::read(string(&v, "regions")?)?)?;
    let mut ids = vec![];
    let mut regions: Vec<Region> = vec![];
    for f in geo["features"]
        .as_array()
        .context("expected GeoJSON features")?
    {
        let g = &f["geometry"];
        let coords = g["coordinates"].clone();
        regions.push(match string(g, "type")? {
            "Polygon" => vec![from_value(coords)?],
            "MultiPolygon" => from_value(coords)?,
            _ => bail!("expected polygon geometry"),
        });
        ids.push(match &f["id"] {
            Value::String(s) => s.clone(),
            Value::Number(n) => n.to_string(),
            _ => bail!("feature requires id"),
        });
    }
    let panel = Panel {
        grid_shape: grid.shape(),
        weights: grid.polygons(&regions)?,
        ids,
        metric,
        window: from_value(v.get("window").cloned().unwrap_or(1.into()))?,
        temperature_offset: from_value(v.get("temperature_offset").cloned().unwrap_or(0.into()))?,
    };
    let mut x = source(&v["x"], grid.shape())?;
    let mut y = v.get("y").map(|v| source(v, grid.shape())).transpose()?;
    let mut file = fs::File::create_new(&args[2])?;
    if let Err(e) = panel.parquet(
        x.as_mut(),
        y.as_mut().map(|v| v.as_mut() as &mut dyn Frames),
        &mut file,
    ) {
        drop(file);
        let _ = fs::remove_file(&args[2]);
        return Err(e);
    }
    file.sync_all()?;
    Ok(())
}
