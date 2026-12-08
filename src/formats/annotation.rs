use anyhow::{Context, Result};
use bigtools::BigBedRead;
use flate2::read::MultiGzDecoder;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

use crate::core::locus::{GenomicLocus, canonical_chrom};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Plus,
    Minus,
    Unknown,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SubFeatureKind {
    Exon,
    Cds,
    Utr5,
    Utr3,
    Block,
}

#[derive(Debug, Clone)]
pub struct SubFeature {
    pub start: u64,
    pub end: u64,
    pub kind: SubFeatureKind,
    /// GFF3/GTF reading-frame phase (`0`, `1`, or `2`) for CDS segments.
    pub phase: Option<u8>,
}

#[derive(Debug, Clone)]
pub struct AnnotationFeature {
    pub id: String,
    pub name: String,
    pub chrom: String,
    /// 1-based inclusive start
    pub start: u64,
    /// 1-based inclusive end
    pub end: u64,
    pub strand: Strand,
    pub score: Option<f32>,
    pub feature_type: String,
    pub thick_start: Option<u64>,
    pub thick_end: Option<u64>,
    pub rgb: Option<[u8; 3]>,
    pub subfeatures: Vec<SubFeature>,
    pub attributes: Vec<(String, String)>,
}

/// Pack annotation features into non-overlapping rows for display.
pub fn pack_features(features: &[AnnotationFeature], collapsed: bool) -> Vec<Vec<usize>> {
    if features.is_empty() {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..features.len()).collect();
    order.sort_by_key(|&i| (features[i].start, features[i].end));

    if collapsed {
        return vec![order];
    }

    let mut rows: Vec<Vec<usize>> = Vec::new();
    let mut row_ends: Vec<u64> = Vec::new();
    for idx in order {
        let f = &features[idx];
        let mut placed = false;
        for (ri, r_end) in row_ends.iter_mut().enumerate() {
            if f.start > *r_end + 4 {
                *r_end = f.end;
                rows[ri].push(idx);
                placed = true;
                break;
            }
        }
        if !placed {
            row_ends.push(f.end);
            rows.push(vec![idx]);
        }
    }
    rows
}

pub enum AnnotationSource {
    /// Loaded in-memory sorted by chromosome (fast for BED, GFF3, GTF up to hundreds of thousands of features).
    IndexedMemory {
        by_chrom: HashMap<String, Vec<AnnotationFeature>>,
        name_index: HashMap<String, GenomicLocus>,
    },
    /// BigBed binary indexed file (`.bb` / `.bigBed`) via `bigtools`
    BigBed {
        path: PathBuf,
        chroms: Vec<String>,
    },
}

impl AnnotationSource {
    pub fn from_features(features: Vec<AnnotationFeature>) -> Self {
        let mut by_chrom: HashMap<String, Vec<AnnotationFeature>> = HashMap::new();
        let mut name_index: HashMap<String, GenomicLocus> = HashMap::new();

        for feat in features {
            let lower_name = feat.name.to_ascii_lowercase();
            if !lower_name.is_empty() && lower_name != "." {
                name_index
                    .entry(lower_name)
                    .or_insert_with(|| GenomicLocus::new(feat.chrom.clone(), feat.start, feat.end));
            }
            let key = canonical_chrom(&feat.chrom);
            by_chrom.entry(key).or_default().push(feat);
        }
        for list in by_chrom.values_mut() {
            list.sort_by_key(|f| (f.start, f.end));
        }

        Self::IndexedMemory {
            by_chrom,
            name_index,
        }
    }

    pub fn open_bed(path: &Path) -> Result<Self> {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        let is_gz = lower.ends_with(".gz") || lower.ends_with(".bgz");
        let f = File::open(path).with_context(|| format!("Failed opening BED {}", path.display()))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::new(f))
        };

        let mut features = Vec::new();
        for (line_idx, line) in reader.lines().enumerate() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty()
                || trimmed.starts_with('#')
                || trimmed.starts_with("track ")
                || trimmed.starts_with("browser ")
            {
                continue;
            }
            if let Some(feat) = parse_bed_line(trimmed, line_idx) {
                features.push(feat);
            }
        }
        Ok(Self::from_features(features))
    }

    pub fn open_bigbed(path: &Path) -> Result<Self> {
        let bb = BigBedRead::open_file(path)
            .map_err(|e| anyhow::anyhow!("Failed opening BigBed {}: {}", path.display(), e))?;
        let chroms = bb
            .chroms()
            .iter()
            .map(|c| c.name.clone())
            .collect::<Vec<_>>();
        Ok(Self::BigBed {
            path: path.to_path_buf(),
            chroms,
        })
    }

    pub fn open_gff_or_gtf(path: &Path) -> Result<Self> {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        let is_gz = lower.ends_with(".gz") || lower.ends_with(".bgz");
        let is_gtf = lower.contains(".gtf");
        let f =
            File::open(path).with_context(|| format!("Failed opening GFF/GTF {}", path.display()))?;
        let reader: Box<dyn BufRead> = if is_gz {
            Box::new(BufReader::new(MultiGzDecoder::new(f)))
        } else {
            Box::new(BufReader::new(f))
        };

        let mut transcripts: HashMap<String, AnnotationFeature> = HashMap::new();
        let mut standalone: Vec<AnnotationFeature> = Vec::new();
        let mut gene_names: HashMap<String, String> = HashMap::new();

        for (line_idx, line) in reader.lines().enumerate() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() || trimmed.starts_with('#') {
                continue;
            }
            let cols: Vec<&str> = trimmed.split('\t').collect();
            if cols.len() < 9 {
                continue;
            }
            let chrom = cols[0].to_string();
            let ftype = cols[2];
            let Ok(start) = cols[3].parse::<u64>() else {
                continue;
            };
            let Ok(end) = cols[4].parse::<u64>() else {
                continue;
            };
            let score = if cols[5] == "." {
                None
            } else {
                cols[5].parse::<f32>().ok()
            };
            let strand = match cols[6] {
                "+" => Strand::Plus,
                "-" => Strand::Minus,
                _ => Strand::Unknown,
            };
            let phase = match cols[7] {
                "0" => Some(0),
                "1" => Some(1),
                "2" => Some(2),
                _ => None,
            };
            let attrs = parse_gff_attributes(cols[8], is_gtf);
            let attr_get = |k: &str| -> Option<String> {
                attrs
                    .iter()
                    .find(|(ak, _)| ak.eq_ignore_ascii_case(k))
                    .map(|(_, v)| v.clone())
            };

            let ftype_lower = ftype.to_ascii_lowercase();
            if ftype_lower == "gene" {
                if let Some(id) = attr_get("ID").or_else(|| attr_get("gene_id")) {
                    let gname = attr_get("Name")
                        .or_else(|| attr_get("gene_name"))
                        .unwrap_or_else(|| id.clone());
                    gene_names.insert(id, gname);
                }
                continue;
            }

            if matches!(
                ftype_lower.as_str(),
                "mrna" | "transcript" | "lnc_rna" | "ncrna" | "rrna" | "trna"
            ) {
                let tid = attr_get("ID")
                    .or_else(|| attr_get("transcript_id"))
                    .unwrap_or_else(|| format!("tx_{}", line_idx));
                let parent_gene = attr_get("Parent")
                    .or_else(|| attr_get("gene_id"))
                    .and_then(|pid| gene_names.get(&pid).cloned());
                let name = attr_get("gene_name")
                    .or_else(|| attr_get("Name"))
                    .or(parent_gene)
                    .or_else(|| attr_get("transcript_name"))
                    .unwrap_or_else(|| tid.clone());

                let entry = transcripts
                    .entry(tid.clone())
                    .or_insert_with(|| AnnotationFeature {
                        id: tid,
                        name: name.clone(),
                        chrom: chrom.clone(),
                        start,
                        end,
                        strand,
                        score,
                        feature_type: ftype.to_string(),
                        thick_start: None,
                        thick_end: None,
                        rgb: None,
                        subfeatures: Vec::new(),
                        attributes: attrs.clone(),
                    });
                entry.start = entry.start.min(start);
                entry.end = entry.end.max(end);
                if entry.name.starts_with("tx_") || entry.name == entry.id {
                    entry.name = name;
                }
                continue;
            }

            let sub_kind = match ftype_lower.as_str() {
                "exon" => Some(SubFeatureKind::Exon),
                "cds" => Some(SubFeatureKind::Cds),
                "five_prime_utr" | "5utr" | "utr5" => Some(SubFeatureKind::Utr5),
                "three_prime_utr" | "3utr" | "utr3" => Some(SubFeatureKind::Utr3),
                _ => None,
            };

            if let Some(kind) = sub_kind {
                let parent_id = attr_get("Parent")
                    .or_else(|| attr_get("transcript_id"))
                    .unwrap_or_else(|| format!("orphan_{}", line_idx));
                // GFF3 Parent can be comma-separated
                for pid in parent_id.split(',') {
                    let pid = pid.trim();
                    let name = attr_get("gene_name")
                        .or_else(|| attr_get("transcript_name"))
                        .or_else(|| attr_get("Name"))
                        .or_else(|| gene_names.get(pid).cloned())
                        .unwrap_or_else(|| pid.to_string());
                    let entry = transcripts
                        .entry(pid.to_string())
                        .or_insert_with(|| AnnotationFeature {
                            id: pid.to_string(),
                            name,
                            chrom: chrom.clone(),
                            start,
                            end,
                            strand,
                            score,
                            feature_type: "transcript".to_string(),
                            thick_start: None,
                            thick_end: None,
                            rgb: None,
                            subfeatures: Vec::new(),
                            attributes: attrs.clone(),
                        });
                    entry.start = entry.start.min(start);
                    entry.end = entry.end.max(end);
                    entry.subfeatures.push(SubFeature {
                        start,
                        end,
                        kind,
                        phase,
                    });
                }
            } else {
                let id = attr_get("ID").unwrap_or_else(|| format!("feat_{}", line_idx));
                let name = attr_get("Name")
                    .or_else(|| attr_get("gene_name"))
                    .unwrap_or_else(|| id.clone());
                standalone.push(AnnotationFeature {
                    id,
                    name,
                    chrom,
                    start,
                    end,
                    strand,
                    score,
                    feature_type: ftype.to_string(),
                    thick_start: None,
                    thick_end: None,
                    rgb: None,
                    subfeatures: Vec::new(),
                    attributes: attrs,
                });
            }
        }

        let mut all: Vec<AnnotationFeature> = transcripts.into_values().collect();
        for tx in &mut all {
            tx.subfeatures.sort_by_key(|s| (s.start, s.end));
        }
        all.extend(standalone);
        Ok(Self::from_features(all))
    }

    pub fn lookup_name(&self, query: &str) -> Option<GenomicLocus> {
        let q = query.trim().to_ascii_lowercase();
        if q.is_empty() {
            return None;
        }
        match self {
            Self::IndexedMemory { name_index, .. } => {
                if let Some(loc) = name_index.get(&q) {
                    return Some(loc.clone());
                }
                // Prefix match fallback
                name_index
                    .iter()
                    .find(|(k, _)| k.starts_with(&q))
                    .map(|(_, v)| v.clone())
            }
            Self::BigBed { .. } => None,
        }
    }

    pub fn search_names(&self, query: &str, limit: usize) -> Vec<(String, GenomicLocus)> {
        let q = query.trim().to_ascii_lowercase();
        if q.is_empty() {
            return Vec::new();
        }
        match self {
            Self::IndexedMemory { name_index, .. } => {
                let mut hits: Vec<(String, GenomicLocus)> = name_index
                    .iter()
                    .filter(|(k, _)| k.contains(&q))
                    .take(limit)
                    .map(|(k, v)| (k.clone(), v.clone()))
                    .collect();
                hits.sort_by(|a, b| a.0.cmp(&b.0));
                hits
            }
            Self::BigBed { .. } => Vec::new(),
        }
    }

    pub fn query(&self, chrom: &str, start: u64, end: u64) -> Result<Vec<AnnotationFeature>> {
        let target_canon = canonical_chrom(chrom);
        match self {
            Self::IndexedMemory { by_chrom, .. } => {
                let Some(list) = by_chrom.get(&target_canon) else {
                    return Ok(Vec::new());
                };
                // Filter overlapping features
                let mut out = Vec::new();
                for f in list {
                    if f.start > end {
                        break;
                    }
                    if f.end >= start {
                        out.push(f.clone());
                        if out.len() >= 5_000 {
                            break;
                        }
                    }
                }
                Ok(out)
            }
            Self::BigBed { path, chroms } => {
                let target_chr = chroms
                    .iter()
                    .find(|c| *c == chrom || canonical_chrom(c) == target_canon)
                    .cloned()
                    .unwrap_or_else(|| chrom.to_string());
                let mut bb = BigBedRead::open_file(path)
                    .map_err(|e| anyhow::anyhow!("Failed opening BigBed: {}", e))?;
                let s0 = start.saturating_sub(1) as u32;
                let e0 = end as u32;
                let mut out = Vec::new();
                if let Ok(iter) = bb.get_interval(&target_chr, s0, e0) {
                    for (idx, item_res) in iter.enumerate() {
                        if let Ok(item) = item_res {
                            let bed_line = format!(
                                "{}\t{}\t{}\t{}",
                                target_chr, item.start, item.end, item.rest
                            );
                            if let Some(feat) = parse_bed_line(&bed_line, idx) {
                                out.push(feat);
                            }
                            if out.len() >= 5_000 {
                                break;
                            }
                        }
                    }
                }
                Ok(out)
            }
        }
    }
}

fn parse_bed_line(line: &str, line_idx: usize) -> Option<AnnotationFeature> {
    let cols: Vec<&str> = line.split(&['\t', ' '][..]).filter(|s| !s.is_empty()).collect();
    if cols.len() < 3 {
        return None;
    }
    let chrom = cols[0].to_string();
    let start0 = cols[1].parse::<u64>().ok()?;
    let end0 = cols[2].parse::<u64>().ok()?;
    let start = start0 + 1; // BED is 0-based half-open -> 1-based inclusive
    let end = end0.max(start);

    let name = cols
        .get(3)
        .copied()
        .filter(|s| !s.is_empty() && *s != ".")
        .unwrap_or("")
        .to_string();
    let score = cols.get(4).and_then(|s| s.parse::<f32>().ok());
    let strand = match cols.get(5).copied() {
        Some("+") => Strand::Plus,
        Some("-") => Strand::Minus,
        _ => Strand::Unknown,
    };
    let thick_start = cols.get(6).and_then(|s| s.parse::<u64>().ok()).map(|v| v + 1);
    let thick_end = cols.get(7).and_then(|s| s.parse::<u64>().ok());
    let rgb = cols.get(8).and_then(|s| {
        let parts: Vec<u8> = s.split(',').filter_map(|p| p.parse::<u8>().ok()).collect();
        if parts.len() == 3 {
            Some([parts[0], parts[1], parts[2]])
        } else {
            None
        }
    });

    let mut subfeatures = Vec::new();
    if cols.len() >= 12 {
        if let Ok(block_count) = cols[9].parse::<usize>() {
            let sizes: Vec<u64> = cols[10]
                .split(',')
                .filter_map(|s| s.parse::<u64>().ok())
                .collect();
            let starts: Vec<u64> = cols[11]
                .split(',')
                .filter_map(|s| s.parse::<u64>().ok())
                .collect();
            for i in 0..block_count.min(sizes.len()).min(starts.len()) {
                let bs = start + starts[i];
                let be = bs + sizes[i].saturating_sub(1);
                subfeatures.push(SubFeature {
                    start: bs,
                    end: be,
                    kind: SubFeatureKind::Block,
                    phase: None,
                });
            }
        }
    }

    Some(AnnotationFeature {
        id: format!("bed_{}", line_idx),
        name,
        chrom,
        start,
        end,
        strand,
        score,
        feature_type: "BED".to_string(),
        thick_start,
        thick_end,
        rgb,
        subfeatures,
        attributes: Vec::new(),
    })
}

fn parse_gff_attributes(raw: &str, is_gtf: bool) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for part in raw.split(';') {
        let trimmed = part.trim();
        if trimmed.is_empty() {
            continue;
        }
        if is_gtf {
            if let Some((k, v)) = trimmed.split_once(' ') {
                out.push((
                    k.trim().to_string(),
                    v.trim().trim_matches('"').to_string(),
                ));
            }
        } else if let Some((k, v)) = trimmed.split_once('=') {
            out.push((k.trim().to_string(), v.trim().to_string()));
        } else if let Some((k, v)) = trimmed.split_once(' ') {
            out.push((
                k.trim().to_string(),
                v.trim().trim_matches('"').to_string(),
            ));
        }
    }
    out
}
