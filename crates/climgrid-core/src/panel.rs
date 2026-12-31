use crate::{Frames, Metric, Sum, Weights};
use anyhow::{Result, ensure};
use arrow_array::{ArrayRef, Float64Array, RecordBatch, StringArray, UInt64Array};
use arrow_schema::{DataType, Field, Schema};
use parquet::{arrow::ArrowWriter, basic::Compression, file::properties::WriterProperties};
use std::{io::Write, sync::Arc};

pub struct Panel {
    pub grid_shape: [usize; 2],
    pub weights: Weights,
    pub ids: Vec<String>,
    pub metric: Metric,
    pub window: usize,
    /// Add to temperatures only (e.g. -273.15 for Kelvin).
    pub temperature_offset: f64,
}
impl Panel {
    pub fn schema() -> Arc<Schema> {
        Arc::new(Schema::new(vec![
            Field::new("region", DataType::Utf8, false),
            Field::new("start", DataType::UInt64, false),
            Field::new("end", DataType::UInt64, false),
            Field::new("observations", DataType::UInt64, false),
            Field::new("value", DataType::Float64, true),
            Field::new("valid_area_sr", DataType::Float64, false),
        ]))
    }
    pub fn batches(
        &self,
        x: &mut dyn Frames,
        mut y: Option<&mut dyn Frames>,
        mut emit: impl FnMut(RecordBatch) -> Result<()>,
    ) -> Result<()> {
        ensure!(
            self.window > 0
                && self.temperature_offset.is_finite()
                && self.metric.valid()
                && !self.ids.is_empty()
                && self.ids.iter().all(|id| !id.trim().is_empty())
                && self
                    .ids
                    .iter()
                    .collect::<std::collections::HashSet<_>>()
                    .len()
                    == self.ids.len()
                && self.ids.len() == self.weights.len(),
            "invalid panel configuration"
        );
        ensure!(
            x.shape() == self.grid_shape
                && self.grid_shape[0].checked_mul(self.grid_shape[1]) == Some(self.weights.size),
            "source grid mismatch"
        );
        ensure!(
            self.metric.paired() == y.is_some()
                && y.as_ref().is_none_or(|v| v.shape() == self.grid_shape),
            "secondary field mismatch"
        );
        let mut a = vec![0.; self.weights.size];
        let mut b = vec![0.; if y.is_some() { a.len() } else { 0 }];
        let mut sums = vec![Sum::default(); self.ids.len()];
        let schema = Self::schema();
        let mut values = vec![0.; sums.len()];
        let mut areas = vec![0.; sums.len()];
        let mut compensation = vec![0.; sums.len()];
        let mut counts = vec![0u64; sums.len()];
        let ids: ArrayRef = Arc::new(StringArray::from(
            self.ids.iter().map(String::as_str).collect::<Vec<_>>(),
        ));
        let mut start = 0u64;
        let mut end = 0u64;
        loop {
            let more = x.next_into(&mut a)?;
            if let Some(v) = y.as_mut() {
                ensure!(v.next_into(&mut b)? == more, "unequal stream lengths")
            }
            if more {
                if self.temperature_offset != 0. {
                    for v in &mut a {
                        *v += self.temperature_offset
                    }
                    if !matches!(self.metric, Metric::WetBulb) {
                        for v in &mut b {
                            *v += self.temperature_offset
                        }
                    }
                }
                self.weights.apply(&a, &b, self.metric, &mut sums)?;
                for (i, s) in sums.iter().enumerate() {
                    if let Some(v) = s.mean() {
                        let increment = v - compensation[i];
                        let next = values[i] + increment;
                        compensation[i] = (next - values[i]) - increment;
                        values[i] = next;
                        areas[i] += s.area;
                        counts[i] += 1
                    }
                }
                end += 1;
            }
            if start < end && (!more || end - start == self.window as u64) {
                let mean = matches!(self.metric, Metric::Mean | Metric::WetBulb);
                let result = Float64Array::from_iter(
                    values
                        .iter()
                        .zip(&counts)
                        .map(|(&v, &n)| (n > 0).then_some(if mean { v / n as f64 } else { v })),
                );
                emit(RecordBatch::try_new(
                    schema.clone(),
                    vec![
                        ids.clone(),
                        Arc::new(UInt64Array::from(vec![start; sums.len()])),
                        Arc::new(UInt64Array::from(vec![end; sums.len()])),
                        Arc::new(UInt64Array::from(counts.clone())),
                        Arc::new(result),
                        Arc::new(Float64Array::from_iter_values(
                            areas.iter().map(|a| a / (end - start) as f64),
                        )),
                    ],
                )?)?;
                start = end;
                values.fill(0.);
                compensation.fill(0.);
                areas.fill(0.);
                counts.fill(0);
            }
            if !more {
                break;
            }
        }
        Ok(())
    }
    pub fn parquet(
        &self,
        x: &mut dyn Frames,
        y: Option<&mut dyn Frames>,
        sink: impl Write + Send,
    ) -> Result<()> {
        let props = WriterProperties::builder()
            .set_compression(Compression::SNAPPY)
            .build();
        let mut writer = ArrowWriter::try_new(sink, Self::schema(), Some(props))?;
        self.batches(x, y, |batch| {
            writer.write(&batch)?;
            Ok(())
        })?;
        writer.close()?;
        Ok(())
    }
}
