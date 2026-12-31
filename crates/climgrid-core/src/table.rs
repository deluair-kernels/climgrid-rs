use crate::Frames;
use anyhow::{Context, Result, bail, ensure};
use csv::{Reader, StringRecord};
use flate2::read::MultiGzDecoder;
use serde_json::Value;
use std::{
    collections::HashSet,
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
};

enum Rows {
    Csv(Box<Reader<Box<dyn Read>>>, StringRecord, Vec<usize>),
    Json(std::vec::IntoIter<Value>),
    Lines(std::io::Lines<BufReader<Box<dyn Read>>>),
}

/// Read selected numeric columns in record order, one full plane at a time.
pub struct Table {
    shape: [usize; 2],
    columns: Vec<String>,
    rows: Rows,
    scale: f64,
    record: usize,
}

fn number(raw: &str) -> Result<f64> {
    let s = raw.trim();
    if ["", "NA", "N/A", "null", "NaN"]
        .iter()
        .any(|v| s.eq_ignore_ascii_case(v))
    {
        return Ok(f64::NAN);
    }
    Ok(s.parse()?)
}

impl Table {
    pub fn open(
        path: impl AsRef<Path>,
        format: &str,
        shape: [usize; 2],
        columns: Vec<String>,
        scale: f64,
    ) -> Result<Self> {
        let size = shape[0].checked_mul(shape[1]).context("plane overflow")?;
        ensure!(
            size > 0
                && !columns.is_empty()
                && size.is_multiple_of(columns.len())
                && columns.iter().all(|c| !c.trim().is_empty())
                && columns.iter().collect::<HashSet<_>>().len() == columns.len()
                && scale.is_finite(),
            "invalid table shape, columns or scale"
        );
        let file = File::open(&path)?;
        let input: Box<dyn Read> = if path.as_ref().extension().is_some_and(|s| s == "gz") {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        let rows = match format {
            "csv" => {
                let mut reader = Reader::from_reader(input);
                let headers = reader.headers()?;
                let mut indices = Vec::new();
                for name in &columns {
                    let mut matches = headers.iter().enumerate().filter(|(_, h)| *h == name);
                    indices.push(
                        matches
                            .next()
                            .with_context(|| format!("missing column {name}"))?
                            .0,
                    );
                    ensure!(matches.next().is_none(), "duplicate column {name}");
                }
                Rows::Csv(Box::new(reader), StringRecord::new(), indices)
            }
            "json" => Rows::Json(
                serde_json::from_reader::<_, Vec<Value>>(BufReader::new(input))?.into_iter(),
            ),
            "jsonl" => Rows::Lines(BufReader::new(input).lines()),
            _ => bail!("unsupported table format"),
        };
        Ok(Self {
            shape,
            columns,
            rows,
            scale,
            record: 0,
        })
    }

    fn read(&mut self, dst: &mut [f64]) -> Result<bool> {
        let row = match &mut self.rows {
            Rows::Csv(reader, record, indices) => {
                if !reader.read_record(record)? {
                    return Ok(false);
                }
                for (v, &i) in dst.iter_mut().zip(indices.iter()) {
                    *v = number(&record[i])? * self.scale;
                }
                return Ok(true);
            }
            Rows::Json(rows) => rows.next(),
            Rows::Lines(lines) => loop {
                let Some(line) = lines.next().transpose()? else {
                    return Ok(false);
                };
                if !line.trim().is_empty() {
                    break Some(serde_json::from_str(&line)?);
                }
            },
        };
        let Some(row) = row else { return Ok(false) };
        for (v, name) in dst.iter_mut().zip(&self.columns) {
            *v = match row
                .get(name)
                .with_context(|| format!("missing column {name}"))?
            {
                Value::Null => f64::NAN,
                Value::String(s) => number(s)?,
                n => n.as_f64().context("expected numeric value")?,
            } * self.scale;
        }
        Ok(true)
    }
}

impl Frames for Table {
    fn shape(&self) -> [usize; 2] {
        self.shape
    }
    fn next_into(&mut self, out: &mut [f64]) -> Result<bool> {
        ensure!(
            out.len() == self.shape[0] * self.shape[1],
            "wrong plane size"
        );
        for (i, dst) in out.chunks_exact_mut(self.columns.len()).enumerate() {
            let n = self.record + 1;
            if !self.read(dst).with_context(|| format!("record {n}"))? {
                ensure!(i == 0, "partial plane after {} records", self.record);
                return Ok(false);
            }
            self.record = n;
        }
        Ok(true)
    }
}
