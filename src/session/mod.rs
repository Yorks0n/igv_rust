use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::core::color::ThemeMode;
use crate::core::locus::GenomicLocus;
use crate::formats::alignment::AlignmentDisplayOptions;
use crate::formats::signal::SignalDisplayOptions;

/// A saved Region of Interest (ROI) / Bookmark.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RegionBookmark {
    pub name: String,
    pub locus: GenomicLocus,
    pub description: String,
    pub color: [u8; 3],
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TrackSessionEntry {
    pub name: String,
    pub path: PathBuf,
    pub visible: bool,
    pub height: f32,
    pub custom_color: Option<[u8; 3]>,
    pub collapsed: bool,
    pub alignment_opts: AlignmentDisplayOptions,
    pub signal_opts: SignalDisplayOptions,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IgvSession {
    pub version: u32,
    pub genome_path: Option<PathBuf>,
    pub locus: GenomicLocus,
    pub theme: ThemeMode,
    pub tracks: Vec<TrackSessionEntry>,
    pub bookmarks: Vec<RegionBookmark>,
}

impl IgvSession {
    pub fn save_to_file(&self, path: &Path) -> Result<()> {
        let json = serde_json::to_string_pretty(self)?;
        fs::write(path, json)
            .with_context(|| format!("Failed writing session file {}", path.display()))?;
        Ok(())
    }

    pub fn load_from_file(path: &Path) -> Result<Self> {
        let data = fs::read_to_string(path)
            .with_context(|| format!("Failed reading session file {}", path.display()))?;
        let session: Self = serde_json::from_str(&data)
            .with_context(|| format!("Invalid session JSON in {}", path.display()))?;
        Ok(session)
    }
}

/// Export bookmarks/ROIs to standard BED format.
pub fn export_bookmarks_bed(bookmarks: &[RegionBookmark], path: &Path) -> Result<()> {
    let mut f = fs::File::create(path)?;
    writeln!(f, "#chrom\tstart\tend\tname\tdescription")?;
    for bm in bookmarks {
        let start0 = bm.locus.start.saturating_sub(1);
        writeln!(
            f,
            "{}\t{}\t{}\t{}\t{}",
            bm.locus.chrom,
            start0,
            bm.locus.end,
            bm.name.replace('\t', " "),
            bm.description.replace('\t', " ")
        )?;
    }
    Ok(())
}

/// Import bookmarks/ROIs from a BED file.
pub fn import_bookmarks_bed(path: &Path) -> Result<Vec<RegionBookmark>> {
    let text = fs::read_to_string(path)?;
    let mut out = Vec::new();
    for (idx, line) in text.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let Ok(start0) = cols[1].parse::<u64>() else {
            continue;
        };
        let Ok(end) = cols[2].parse::<u64>() else {
            continue;
        };
        let name = cols
            .get(3)
            .copied()
            .filter(|s| !s.is_empty())
            .map(|s| s.to_string())
            .unwrap_or_else(|| format!("ROI_{}", idx + 1));
        let desc = cols.get(4).copied().unwrap_or("").to_string();
        out.push(RegionBookmark {
            name,
            locus: GenomicLocus::new(cols[0], start0 + 1, end.max(start0 + 1)),
            description: desc,
            color: [234, 179, 8],
        });
    }
    Ok(out)
}
