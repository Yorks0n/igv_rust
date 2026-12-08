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

        match self {
            Self::BigWig { path, chroms } => {
                let Some((target_chr, chr_len)) = chroms
                    .iter()
                    .find(|(c, _)| c == chrom || canonical_chrom(c) == target_canon)
                else {
                    return Ok(Vec::new());
                };
                let mut bw = BigWigRead::open_file(path)
                    .map_err(|e| anyhow::anyhow!("Failed opening BigWig: {}", e))?;
                let s0 = start.saturating_sub(1).min(*chr_len) as u32;
                let e0 = end.min(*chr_len).max(s0 as u64 + 1) as u32;
                let span = (e0 - s0) as u64;

                let mut raw = Vec::new();
                if span <= 200_000 {
                    if let Ok(iter) = bw.get_interval(target_chr, s0, e0) {
                        for item in iter.flatten() {
                            raw.push(SignalBin {
                                start: item.start as u64 + 1,
                                end: (item.end as u64).max(item.start as u64 + 1),
                                value: item.value,
                            });
                        }
                    }
                } else {
                    // Use BigWig values_for_region_binning via get_interval or zoom levels
                    if let Ok(vals) = bw.values(target_chr, s0, e0) {
                        let step = (vals.len() / num_bins).max(1);
                        for (bi, chunk) in vals.chunks(step).enumerate() {
                            let valid: Vec<f32> =
                                chunk.iter().copied().filter(|v| v.is_finite()).collect();
                            if !valid.is_empty() {
                                let avg = valid.iter().sum::<f32>() / valid.len() as f32;
                                let bs = start + (bi * step) as u64;
                                let be = (bs + step as u64 - 1).min(end);
                                raw.push(SignalBin {
                                    start: bs,
                                    end: be,
                                    value: avg,
                                });
                            }
                        }
                    }
                }
                Ok(downsample_bins(raw, start, end, num_bins))
            }
            Self::BedGraphMemory { by_chrom } => {
                let Some(list) = by_chrom.get(&target_canon) else {
                    return Ok(Vec::new());
                };
                let mut raw = Vec::new();
                for b in list {
                    if b.start > end {
                        break;
                    }
                    if b.end >= start {
                        raw.push(b.clone());
                    }
                }
                Ok(downsample_bins(raw, start, end, num_bins))
            }
        }
    }
}

fn downsample_bins(
    bins: Vec<SignalBin>,
    start: u64,
    end: u64,
    max_bins: usize,
) -> Vec<SignalBin> {
    if bins.len() <= max_bins {
        return bins;
    }
    let span = (end.saturating_sub(start) + 1) as f64;
    let bin_w = (span / max_bins as f64).max(1.0);
    let mut accum: Vec<(f32, u32, f32)> = vec![(0.0, 0, f32::NEG_INFINITY); max_bins];

    for b in bins {
        let mid = (b.start.max(start) + b.end.min(end)) as f64 * 0.5;
        let idx = (((mid - start as f64) / bin_w).floor() as isize).clamp(0, max_bins as isize - 1)
            as usize;
        accum[idx].0 += b.value;
        accum[idx].1 += 1;
        if b.value.abs() > accum[idx].2.abs() || accum[idx].2 == f32::NEG_INFINITY {
            accum[idx].2 = b.value;
        }
    }

    let mut out = Vec::with_capacity(max_bins);
    for (i, (sum, cnt, peak)) in accum.into_iter().enumerate() {
        if cnt > 0 {
            let bs = start + (i as f64 * bin_w).floor() as u64;
            let be = (start + ((i + 1) as f64 * bin_w).floor() as u64)
                .saturating_sub(1)
                .max(bs)
                .min(end);
            // Preserve peaks visually while averaging moderate signals
            let val = if peak.abs() > (sum / cnt as f32).abs() * 1.5 {
                peak
            } else {
                sum / cnt as f32
            };
            out.push(SignalBin {
                start: bs,
                end: be,
                value: val,
            });
        }
    }
    out
}
