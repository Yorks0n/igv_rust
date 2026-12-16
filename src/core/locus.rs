use serde::{Deserialize, Serialize};
use std::fmt;

/// Basic metadata about a chromosome / contig in the loaded reference.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub struct ChromosomeInfo {
    pub name: String,
    pub length: u64,
}

/// 1-based inclusive genomic interval: `chrom:start-end`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, Hash)]
pub struct GenomicLocus {
    pub chrom: String,
    /// 1-based inclusive start coordinate.
    pub start: u64,
    /// 1-based inclusive end coordinate.
    pub end: u64,
}

impl GenomicLocus {
    pub fn new(chrom: impl Into<String>, start: u64, end: u64) -> Self {
        let s = start.max(1);
        let e = end.max(s);
        Self {
            chrom: chrom.into(),
            start: s,
            end: e,
        }
    }

    pub fn len(&self) -> u64 {
        self.end.saturating_sub(self.start) + 1
    }

    pub fn is_empty(&self) -> bool {
        self.end < self.start
    }

    pub fn center(&self) -> u64 {
        self.start + (self.end.saturating_sub(self.start)) / 2
    }

    /// Clamp locus within `[1, chrom_len]`.
    pub fn clamp(&mut self, chrom_len: u64) {
        let max_len = chrom_len.max(1);
        let span = self.len().min(max_len);
        if self.start < 1 {
            self.start = 1;
            self.end = span;
        }
        if self.end > max_len {
            self.end = max_len;
            self.start = max_len.saturating_sub(span) + 1;
        }
        if self.start < 1 {
            self.start = 1;
        }
        if self.end < self.start {
            self.end = self.start;
        }
    }

    /// Parse strings such as:
    /// - `chr1:1,000-2,000`
    /// - `chr1:1000-2000`
    /// - `chr1:1500` (centers a +/- 250bp window around 1500)
    /// - `chr1` (whole chromosome if found in `chroms`)
    /// - `1000-2000` (keeps `current_chrom`)
    pub fn parse(input: &str, current_chrom: &str, chroms: &[ChromosomeInfo]) -> Option<Self> {
        let trimmed = input.trim();
        if trimmed.is_empty() {
            return None;
        }

        let clean_num = |s: &str| -> Option<u64> {
            let n = s.trim();
            if n.is_empty() || !n.bytes().all(|c| c.is_ascii_digit() || c == b',') {
                return None;
            }
            if n.contains(',') {
                let mut parts = n.split(',');
                if !(1..=3).contains(&parts.next()?.len()) || !parts.all(|p| p.len() == 3) {
                    return None;
                }
            }
            n.replace(',', "").parse().ok()
        };

        // Check `chrom:range`
        if let Some((chrom_part, range_part)) = trimmed.split_once(':') {
            let chrom = if chroms.is_empty() && !chrom_part.trim().is_empty() {
                chrom_part.trim().to_owned()
            } else {
                resolve_chrom_name(chrom_part.trim(), chroms)?
            };
            let chrom_len = chroms
                .iter()
                .find(|c| c.name == chrom)
                .map(|c| c.length)
                .unwrap_or(u64::MAX / 2);

            let range_part = range_part.trim();
            let mut locus = if let Some((s, e)) = range_part.split_once('-') {
                let start = clean_num(s)?;
                let end = clean_num(e)?;
                Self::new(chrom, start.min(end), start.max(end))
            } else if let Some((s, e)) = range_part.split_once("..") {
                let start = clean_num(s)?;
                let end = clean_num(e)?;
                Self::new(chrom, start.min(end), start.max(end))
            } else {
                let pos = clean_num(range_part)?;
                let half = 250u64;
                Self::new(chrom, pos.saturating_sub(half).max(1), pos.saturating_add(half))
            };
            if chrom_len < u64::MAX / 2 {
                locus.clamp(chrom_len);
            }
            return Some(locus);
        }

        // Check `start-end` without chromosome
        if let Some((s, e)) = trimmed.split_once('-') {
            if let (Some(start), Some(end)) = (clean_num(s), clean_num(e)) {
                if !current_chrom.is_empty() {
                    let mut locus = Self::new(current_chrom, start.min(end), start.max(end));
                    if let Some(info) = chroms.iter().find(|c| c.name == current_chrom) {
                        locus.clamp(info.length);
                    }
                    return Some(locus);
                }
            }
        }

        // Check exact chromosome name
        if let Some(chrom) = resolve_chrom_name(trimmed, chroms) {
            if let Some(info) = chroms.iter().find(|c| c.name == chrom) {
                return Some(Self::new(info.name.clone(), 1, info.length));
            }
        }

        // Single coordinate on current chromosome
        if let Some(pos) = clean_num(trimmed) {
            if !current_chrom.is_empty() {
                let mut locus = Self::new(
                    current_chrom,
                    pos.saturating_sub(250).max(1),
                    pos.saturating_add(250),
                );
                if let Some(info) = chroms.iter().find(|c| c.name == current_chrom) {
                    locus.clamp(info.length);
                }
                return Some(locus);
            }
        }

        None
    }

    pub fn format_pretty(&self) -> String {
        format!(
            "{}:{}-{}",
            self.chrom,
            format_bp_number(self.start),
            format_bp_number(self.end)
        )
    }
}

impl fmt::Display for GenomicLocus {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}:{}-{}", self.chrom, self.start, self.end)
    }
}

/// Normalize chromosome names when matching across FASTA, BAM, VCF, BED, GFF (`chr1` <-> `1`, `chrM` <-> `MT`).
pub fn resolve_chrom_name(query: &str, chroms: &[ChromosomeInfo]) -> Option<String> {
    // 1. Exact match
    if let Some(c) = chroms.iter().find(|c| c.name == query) {
        return Some(c.name.clone());
    }
    // 2. Case-insensitive exact match
    let q_lower = query.to_ascii_lowercase();
    if let Some(c) = chroms
        .iter()
        .find(|c| c.name.to_ascii_lowercase() == q_lower)
    {
        return Some(c.name.clone());
    }
    // 3. Strip or add `chr` prefix, handle chrM <-> MT
    let canonical = canonical_chrom(&q_lower);
    if let Some(c) = chroms
        .iter()
        .find(|c| canonical_chrom(&c.name.to_ascii_lowercase()) == canonical)
    {
        return Some(c.name.clone());
    }
    None
}

pub fn canonical_chrom(name: &str) -> String {
    let lower = name.to_ascii_lowercase();
    let stripped = lower.strip_prefix("chr").unwrap_or(&lower);
    match stripped {
        "m" | "mt" | "mtdna" => "mt".to_string(),
        other => other.to_string(),
    }
}

/// Format integer with thousand separators: `7668400` -> `7,668,400`.
pub fn format_bp_number(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    let len = s.len();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (len - i) % 3 == 0 {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

/// Format span human-readably (`1.25 Mb`, `42.3 kb`, `350 bp`).
pub fn format_span(bp: u64) -> String {
    if bp >= 1_000_000 {
        format!("{:.2} Mb", bp as f64 / 1_000_000.0)
    } else if bp >= 1_000 {
        format!("{:.1} kb", bp as f64 / 1_000.0)
    } else {
        format!("{} bp", bp)
    }
}

/// Viewport handles coordinate mapping between genomic positions and screen X pixels,
/// plus smooth zoom/pan and navigation history.
#[derive(Debug, Clone)]
pub struct Viewport {
    pub locus: GenomicLocus,
    pub chrom_len: u64,
    history: Vec<GenomicLocus>,
    history_idx: usize,
}

impl Viewport {
    pub fn new(locus: GenomicLocus, chrom_len: u64) -> Self {
        let mut l = locus;
        l.clamp(chrom_len);
        Self {
            history: vec![l.clone()],
            history_idx: 0,
            locus: l,
            chrom_len: chrom_len.max(1),
        }
    }

    pub fn navigate(&mut self, mut locus: GenomicLocus, chrom_len: u64) {
        self.chrom_len = chrom_len.max(1);
        locus.clamp(self.chrom_len);
        if locus == self.locus {
            return;
        }
        self.locus = locus.clone();
        if self.history_idx + 1 < self.history.len() {
            self.history.truncate(self.history_idx + 1);
        }
        self.history.push(locus);
        if self.history.len() > 200 {
            self.history.remove(0);
        }
        self.history_idx = self.history.len() - 1;
    }

    pub fn can_go_back(&self) -> bool {
        self.history_idx > 0
    }

    pub fn can_go_forward(&self) -> bool {
        self.history_idx + 1 < self.history.len()
    }

    pub fn go_back(&mut self, chroms: &[ChromosomeInfo]) -> bool {
        if self.can_go_back() {
            self.history_idx -= 1;
            self.locus = self.history[self.history_idx].clone();
            if let Some(c) = chroms.iter().find(|c| c.name == self.locus.chrom) {
                self.chrom_len = c.length.max(1);
            }
            true
        } else {
            false
        }
    }

    pub fn go_forward(&mut self, chroms: &[ChromosomeInfo]) -> bool {
        if self.can_go_forward() {
            self.history_idx += 1;
            self.locus = self.history[self.history_idx].clone();
            if let Some(c) = chroms.iter().find(|c| c.name == self.locus.chrom) {
                self.chrom_len = c.length.max(1);
            }
            true
        } else {
            false
        }
    }

    /// Zoom around `anchor_frac` in `[0.0, 1.0]` by `factor` (< 1.0 zooms in, > 1.0 zooms out).
    pub fn zoom(&mut self, factor: f64, anchor_frac: f64) {
        let anchor_frac = anchor_frac.clamp(0.0, 1.0);
        let cur_span = self.locus.len() as f64;
        let min_span = 20.0_f64.min(self.chrom_len as f64);
        let new_span = (cur_span * factor).clamp(min_span, self.chrom_len as f64);

        let anchor_bp = self.locus.start as f64 + anchor_frac * cur_span;
        let new_start = (anchor_bp - anchor_frac * new_span).round().max(1.0) as u64;
        let new_end = (new_start as f64 + new_span - 1.0).round() as u64;

        let mut next = GenomicLocus::new(self.locus.chrom.clone(), new_start, new_end);
        next.clamp(self.chrom_len);
        self.locus = next;
    }

    /// Pan by a signed number of base pairs.
    pub fn pan_bp(&mut self, delta_bp: i64) {
        let span = self.locus.len();
        let new_start = if delta_bp >= 0 {
            self.locus.start.saturating_add(delta_bp as u64)
        } else {
            self.locus.start.saturating_sub(delta_bp.unsigned_abs())
        };
        let max_start = self.chrom_len.saturating_sub(span) + 1;
        let clamped_start = new_start.clamp(1, max_start.max(1));
        let clamped_end = (clamped_start + span - 1).min(self.chrom_len);
        self.locus.start = clamped_start;
        self.locus.end = clamped_end.max(clamped_start);
    }

    /// Commit current locus to history (called after mouse drag or wheel settles).
    pub fn push_history_if_changed(&mut self) {
        if self.history.get(self.history_idx) != Some(&self.locus) {
            if self.history_idx + 1 < self.history.len() {
                self.history.truncate(self.history_idx + 1);
            }
            self.history.push(self.locus.clone());
            if self.history.len() > 200 {
                self.history.remove(0);
            }
            self.history_idx = self.history.len() - 1;
        }
    }

    /// Pixels per base pair for a given track canvas width.
    pub fn px_per_bp(&self, width: f32) -> f64 {
        width as f64 / (self.locus.len().max(1) as f64)
    }

    /// Convert a 1-based genomic position (left edge of base `pos`) to screen X coordinate.
    pub fn bp_to_x(&self, pos: u64, x_left: f32, width: f32) -> f32 {
        let rel = (pos as f64 - self.locus.start as f64) / (self.locus.len().max(1) as f64);
        x_left + (rel * width as f64) as f32
    }

    /// Convert a 1-based inclusive interval `[start, end]` to `(x0, x1)` screen coordinates.
    pub fn interval_to_x(&self, start: u64, end: u64, x_left: f32, width: f32) -> (f32, f32) {
        let len = self.locus.len().max(1) as f64;
        let x0 = x_left + (((start as f64 - self.locus.start as f64) / len) * width as f64) as f32;
        let x1 =
            x_left + ((((end + 1) as f64 - self.locus.start as f64) / len) * width as f64) as f32;
        (x0, x1)
    }

    /// Convert screen X coordinate back to 1-based genomic position.
    pub fn x_to_bp(&self, x: f32, x_left: f32, width: f32) -> u64 {
        if width <= 0.0 {
            return self.locus.start;
        }
        let frac = ((x - x_left) / width).clamp(0.0, 1.0) as f64;
        let bp = self.locus.start as f64 + frac * (self.locus.len().max(1) as f64);
        (bp.floor() as u64).clamp(1, self.chrom_len)
    }

    /// Compute nice human-readable ruler tick interval for a given width.
    pub fn tick_interval(&self, width: f32) -> u64 {
        let approx_ticks = (width / 120.0).max(2.0) as f64;
        let raw = (self.locus.len() as f64 / approx_ticks).max(1.0);
        let mag = 10_f64.powf(raw.log10().floor());
        let norm = raw / mag;
        let nice = if norm <= 1.0 {
            1.0
        } else if norm <= 2.0 {
            2.0
        } else if norm <= 5.0 {
            5.0
        } else {
            10.0
        };
        (nice * mag).round().max(1.0) as u64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_locus_parse() {
        let chroms = vec![
            ChromosomeInfo {
                name: "chr17".into(),
                length: 83_257_441,
            },
            ChromosomeInfo {
                name: "chr1".into(),
                length: 248_956_422,
            },
        ];
        let l1 = GenomicLocus::parse("chr17:7,668,400-7,687,550", "chr1", &chroms).unwrap();
        assert_eq!(l1.chrom, "chr17");
        assert_eq!(l1.start, 7_668_400);
        assert_eq!(l1.end, 7_687_550);

        let l2 = GenomicLocus::parse("17:1000-2000", "chr1", &chroms).unwrap();
        assert_eq!(l2.chrom, "chr17");
        assert_eq!(l2.start, 1000);
        assert_eq!(l2.end, 2000);

        let l3 = GenomicLocus::parse("chr1", "chr17", &chroms).unwrap();
        assert_eq!(l3.chrom, "chr1");
        assert_eq!(l3.end, 248_956_422);
    }

    #[test]
    fn test_viewport_coord_roundtrip() {
        let vp = Viewport::new(GenomicLocus::new("chr1", 1000, 1999), 10_000);
        let x = vp.bp_to_x(1500, 100.0, 1000.0);
        assert!((x - 600.0).abs() < 0.01);
        assert_eq!(vp.x_to_bp(600.0, 100.0, 1000.0), 1500);
    }
}
