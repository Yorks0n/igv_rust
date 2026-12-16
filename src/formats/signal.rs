use anyhow::{Context, Result};
use bigtools::BigWigRead;
use flate2::read::MultiGzDecoder;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::core::locus::canonical_chrom;

#[derive(Debug, Clone)]
pub struct SignalBin {
    /// 1-based inclusive start
    pub start: u64,
    /// 1-based inclusive end
    pub end: u64,
    pub value: f32,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum SignalScaleMode {
    Auto,
    Fixed { min: f32, max: f32 },
    Log,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SignalStyle {
    Bar,
    Area,
    Line,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SignalDisplayOptions {
    pub scale_mode: SignalScaleMode,
    pub style: SignalStyle,
}

impl Default for SignalDisplayOptions {
    fn default() -> Self {
        Self {
            scale_mode: SignalScaleMode::Auto,
            style: SignalStyle::Area,
        }
    }
}

pub enum SignalSource {
    BigWig {
        path: PathBuf,
        chroms: Vec<(String, u64)>,
    },
    BedGraphMemory {
        by_chrom: HashMap<String, Vec<SignalBin>>,
    },
}

impl SignalSource {
    pub fn from_bins(chrom: &str, mut bins: Vec<SignalBin>) -> Self {
        bins.sort_by_key(|b| b.start);
        let mut by_chrom = HashMap::new();
        by_chrom.insert(canonical_chrom(chrom), bins);
        Self::BedGraphMemory { by_chrom }
    }

    pub fn open_bigwig(path: &Path) -> Result<Self> {
        let bw = BigWigRead::open_file(path)
            .map_err(|e| anyhow::anyhow!("Failed opening BigWig {}: {}", path.display(), e))?;
        let chroms = bw
            .chroms()
            .iter()
            .map(|c| (c.name.clone(), c.length as u64))
            .collect();
        Ok(Self::BigWig {
            path: path.to_path_buf(),
            chroms,
        })
    }

    pub fn open_bedgraph(path: &Path) -> Result<Self> {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        let is_gz = lower.ends_with(".gz") || lower.ends_with(".bgz");
        let f = File::open(path)
            .with_context(|| format!("Failed opening BedGraph {}", path.display()))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::new(f))
        };

        let mut by_chrom: HashMap<String, Vec<SignalBin>> = HashMap::new();
        for line in reader.lines() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                continue;
            }
            let cols: Vec<&str> = trimmed.split_whitespace().collect();
            if cols.len() < 4 {
                continue;
            }
            let Ok(start0) = cols[1].parse::<u64>() else {
                continue;
            };
            let Ok(end0) = cols[2].parse::<u64>() else {
                continue;
            };
            let Ok(val) = cols[3].parse::<f32>() else {
                continue;
            };
            by_chrom
                .entry(canonical_chrom(cols[0]))
                .or_default()
                .push(SignalBin {
                    start: start0 + 1,
                    end: end0.max(start0 + 1),
                    value: val,
                });
        }
        for bins in by_chrom.values_mut() {
            bins.sort_by_key(|b| b.start);
        }
        Ok(Self::BedGraphMemory { by_chrom })
    }

    pub fn query(
        &self,
        chrom: &str,
        start: u64,
        end: u64,
        target_bins: usize,
    ) -> Result<Vec<SignalBin>> {
        let target_canon = canonical_chrom(chrom);
        let num_bins = target_bins.clamp(64, 2000);

        let mut acc = Bins::new(start, end, num_bins);
        match self {
            Self::BigWig { path, chroms } => {
                let Some((name, len)) = chroms
                    .iter()
                    .find(|(c, _)| c == chrom || canonical_chrom(c) == target_canon)
                else {
                    return Ok(Vec::new());
                };
                if start > *len {
                    return Ok(Vec::new());
                }
                let mut bw =
                    BigWigRead::open_file(path).map_err(|e| anyhow::anyhow!("BigWig open: {e}"))?;
                let lo = start.saturating_sub(1) as u32;
                let hi = end.min(*len) as u32;
                // Require at least two summaries per output bin when choosing a zoom level.
                let level = choose_zoom(
                    bw.info().zoom_headers.iter().map(|h| h.reduction_level),
                    acc.width,
                );
                if let Some(level) = level {
                    let iter = bw
                        .get_zoom_interval(name, lo, hi, level)
                        .map_err(|e| anyhow::anyhow!("BigWig zoom: {e:?}"))?;
                    for item in iter {
                        let item =
                            item.map_err(|e| anyhow::anyhow!("BigWig zoom record: {e:?}"))?;
                        let bases = item.summary.bases_covered as f64;
                        if bases > 0. && item.end > item.start {
                            acc.add(
                                item.start as u64 + 1,
                                item.end as u64,
                                item.summary.sum / bases,
                                bases / f64::from(item.end - item.start),
                            );
                        }
                    }
                    return Ok(acc.finish(false));
                }
                let iter = bw
                    .get_interval(name, lo, hi)
                    .map_err(|e| anyhow::anyhow!("BigWig interval: {e}"))?;
                for item in iter {
                    let item = item.map_err(|e| anyhow::anyhow!("BigWig record: {e}"))?;
                    acc.add(
                        item.start as u64 + 1,
                        item.end as u64,
                        item.value as f64,
                        1.,
                    );
                }
            }
            Self::BedGraphMemory { by_chrom } => {
                if let Some(list) = by_chrom.get(&target_canon) {
                    for b in list
                        .iter()
                        .take_while(|b| b.start <= end)
                        .filter(|b| b.end >= start)
                    {
                        acc.add(b.start, b.end, b.value as f64, 1.);
                    }
                }
            }
        }
        Ok(acc.finish(true))
    }
}

fn choose_zoom(levels: impl Iterator<Item = u32>, width: u64) -> Option<u32> {
    levels
        .filter(|&level| level > 0 && u64::from(level) * 2 <= width)
        .max()
}

// Weighted sums use covered bases. Missing spans never contribute synthetic zeroes.
struct Bins {
    start: u64,
    end: u64,
    width: u64,
    sums: Vec<(f64, f64)>,
    detail: Vec<SignalBin>,
}

impl Bins {
    fn new(start: u64, end: u64, count: usize) -> Self {
        let span = end.saturating_sub(start) + 1;
        let width = span.div_ceil(count as u64);
        Self {
            start,
            end,
            width,
            sums: vec![(0., 0.); span.div_ceil(width) as usize],
            detail: Vec::new(),
        }
    }
    fn add(&mut self, start: u64, end: u64, value: f64, covered: f64) {
        let lo = start.max(self.start);
        let hi = end.min(self.end);
        if hi < lo || !value.is_finite() {
            return;
        }
        if self.detail.len() <= self.sums.len() {
            self.detail.push(SignalBin {
                start: lo,
                end: hi,
                value: value as f32,
            });
        }
        for i in (lo - self.start) / self.width..=(hi - self.start) / self.width {
            let left = self.start + i * self.width;
            let right = left.saturating_add(self.width - 1);
            let w = (hi.min(right) - lo.max(left) + 1) as f64 * covered;
            let (sum, n) = &mut self.sums[i as usize];
            *sum += value * w;
            *n += w;
        }
    }
    fn finish(self, allow_detail: bool) -> Vec<SignalBin> {
        if allow_detail && self.detail.len() <= self.sums.len() {
            return self.detail;
        }
        self.sums
            .into_iter()
            .enumerate()
            .filter_map(|(i, (sum, n))| {
                if n == 0. {
                    return None;
                }
                let start = self.start + i as u64 * self.width;
                Some(SignalBin {
                    start,
                    end: start.saturating_add(self.width - 1).min(self.end),
                    value: (sum / n) as f32,
                })
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn zoom_and_memory_are_pixel_bounded() {
        assert_eq!(choose_zoom([16, 256, 1024].into_iter(), 512), Some(256));
        assert_eq!(choose_zoom([16].into_iter(), 10), None);
        let mut bins = Bins::new(1, 250_000_000, 1000);
        bins.add(1, 250_000_000, 2., 1.);
        let out = bins.finish(false);
        assert_eq!(out.len(), 1000);
        assert_eq!(out.last().unwrap().end, 250_000_000);
    }
    #[test]
    fn weighted_bins_clip_and_ignore_gaps() {
        let mut bins = Bins::new(11, 40, 3);
        bins.add(1, 12, 1., 1.);
        bins.add(13, 25, 6., 1.);
        let out = bins.finish(false);
        assert_eq!(out.len(), 2);
        assert_eq!(out[0].value, 5.);
        assert_eq!(out[1].value, 6.);
    }
}
