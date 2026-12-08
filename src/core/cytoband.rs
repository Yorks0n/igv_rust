use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::core::locus::canonical_chrom;

/// Standard UCSC/ISCN Giemsa cytogenetic staining classes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CytoStain {
    Gneg,
    Gpos25,
    Gpos50,
    Gpos75,
    Gpos100,
    Acen,
    Gvar,
    Stalk,
    Unknown,
}

impl CytoStain {
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "gneg" => Self::Gneg,
            "gpos25" => Self::Gpos25,
            "gpos50" => Self::Gpos50,
            "gpos75" => Self::Gpos75,
            "gpos100" | "gpos" => Self::Gpos100,
            "acen" => Self::Acen,
            "gvar" => Self::Gvar,
            "stalk" => Self::Stalk,
            _ => Self::Unknown,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Gneg => "gneg (GC-rich, light band)",
            Self::Gpos25 => "gpos25 (25% Giemsa dark)",
            Self::Gpos50 => "gpos50 (50% Giemsa dark)",
            Self::Gpos75 => "gpos75 (75% Giemsa dark)",
            Self::Gpos100 => "gpos100 (AT-rich, darkest band)",
            Self::Acen => "acen (Centromere)",
            Self::Gvar => "gvar (Variable heterochromatin)",
            Self::Stalk => "stalk (Acrocentric stalk)",
            Self::Unknown => "unknown",
        }
    }
}

#[derive(Debug, Clone)]
pub struct CytoBand {
    pub chrom: String,
    /// 1-based inclusive start
    pub start: u64,
    /// 1-based inclusive end
    pub end: u64,
    pub name: String,
    pub stain: CytoStain,
}

#[derive(Debug, Clone, Default)]
pub struct CytoBandSet {
    pub source_name: Option<String>,
    by_chrom: HashMap<String, Vec<CytoBand>>,
}

impl CytoBandSet {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn from_bands(source_name: impl Into<String>, bands: Vec<CytoBand>) -> Self {
        let mut by_chrom: HashMap<String, Vec<CytoBand>> = HashMap::new();
        for b in bands {
            by_chrom
                .entry(canonical_chrom(&b.chrom))
                .or_default()
                .push(b);
        }
        for list in by_chrom.values_mut() {
            list.sort_by_key(|b| b.start);
        }
        Self {
            source_name: Some(source_name.into()),
            by_chrom,
        }
    }

    /// Parse standard UCSC/IGV `cytoBand.txt` or `cytoBandIdeo.txt` (plain or `.gz`).
    /// Format (0-based half-open): `chrom  chromStart  chromEnd  name  gieStain`
    pub fn open(path: &Path) -> Result<Self> {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        let is_gz = lower.ends_with(".gz") || lower.ends_with(".bgz");
        let f = File::open(path)
            .with_context(|| format!("Failed opening CytoBand file {}", path.display()))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::new(f))
        };

        let mut bands = Vec::new();
        for line in reader.lines() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 4 {
                continue;
            }
            let Ok(start0) = cols[1].parse::<u64>() else {
                continue;
            };
            let Ok(end0) = cols[2].parse::<u64>() else {
                continue;
            };
            let name = cols[3].to_string();
            let stain = cols
                .get(4)
                .map(|s| CytoStain::parse(s))
                .unwrap_or(CytoStain::Unknown);
            bands.push(CytoBand {
                chrom: cols[0].to_string(),
                start: start0 + 1,
                end: end0.max(start0 + 1),
                name,
                stain,
            });
        }

        let source_name = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("cytoBand")
            .to_string();
        Ok(Self::from_bands(source_name, bands))
    }

    /// Try to auto-discover a sibling `cytoBand*.txt(.gz)` next to a FASTA file.
    pub fn find_near_fasta(fasta_path: &Path) -> Option<PathBuf> {
        let dir = fasta_path.parent()?;
        for candidate in [
            "cytoBandIdeo.txt",
            "cytoBandIdeo.txt.gz",
            "cytoBand.txt",
            "cytoBand.txt.gz",
        ] {
            let p = dir.join(candidate);
            if p.exists() {
                return Some(p);
            }
        }
        None
    }

    pub fn bands_for(&self, chrom: &str) -> Option<&[CytoBand]> {
        self.by_chrom.get(&canonical_chrom(chrom)).map(|v| v.as_slice())
    }

    pub fn is_empty(&self) -> bool {
        self.by_chrom.is_empty()
    }
}
