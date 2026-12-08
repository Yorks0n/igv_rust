use anyhow::{Result, anyhow};

use crate::core::genome::{ReferenceGenome, reverse_complement, translate_codon};
use crate::formats::annotation::{AnnotationFeature, Strand, SubFeature, SubFeatureKind};

/// JBrowse 2-inspired feature sequence extraction modes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FeatureSeqMode {
    /// Stitched coding sequence (CDS only, 5'→3')
    Cds,
    /// Translated protein amino acid sequence from stitched CDS
    Protein,
    /// Spliced cDNA / mRNA (all exons stitched 5'→3', including UTRs + CDS)
    Cdna,
    /// Individual exons / CDS / blocks as separate FASTA records
    ExonsIndividual,
    /// Full genomic span (with full introns, region-highlighted)
    Genomic,
    /// Genomic span + configurable upstream (5') and downstream (3') flanking bases
    GenomicFlanked,
    /// Genomic span with long introns collapsed to N bp around splice junctions (+/- flank)
    GenomicIntronCollapsed,
}

impl FeatureSeqMode {
    pub fn label(self) -> &'static str {
        match self {
            Self::Cds => "CDS (Coding Sequence)",
            Self::Protein => "Protein (Translation)",
            Self::Cdna => "cDNA (Spliced Exons)",
            Self::ExonsIndividual => "Exons (Multi-FASTA)",
            Self::Genomic => "Genomic (Full Introns)",
            Self::GenomicFlanked => "Genomic +/- Up/Downstream",
            Self::GenomicIntronCollapsed => "Genomic (Collapsed Introns)",
        }
    }

    pub fn short_tag(self) -> &'static str {
        match self {
            Self::Cds => "CDS",
            Self::Protein => "PROTEIN",
            Self::Cdna => "cDNA",
            Self::ExonsIndividual => "EXONS",
            Self::Genomic => "GENOMIC",
            Self::GenomicFlanked => "GENOMIC_FLANKED",
            Self::GenomicIntronCollapsed => "GENOMIC_INTRON_TRIM",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqSegmentKind {
    Upstream,
    Downstream,
    Utr5,
    Utr3,
    Cds,
    Exon,
    Intron,
    Protein,
    Header,
    Ellipsis,
}

#[derive(Debug, Clone)]
pub struct SeqSegment {
    pub kind: SeqSegmentKind,
    pub text: String,
}

#[derive(Debug, Clone)]
pub struct SubFeatureSeqInfo {
    pub label: String,
    pub kind: SubFeatureKind,
    pub start: u64,
    pub end: u64,
    pub len: u64,
    pub phase: Option<u8>,
}

#[derive(Debug, Clone)]
pub struct FeatureSeqOptions {
    pub mode: FeatureSeqMode,
    /// If true (default), reverse-complement `-` strand features so sequence is in 5'→3' transcript order.
    pub strand_aware: bool,
    /// Flanking bases upstream (5') & downstream (3') for flanked genomic modes.
    pub flank_bp: u64,
    /// Intron bases retained on each side of a splice site in collapsed-intron mode.
    pub intron_bp: u64,
    /// Format exons/CDS/UTR as UPPERCASE and introns/flanks as lowercase (classic primer-design convention).
    pub case_by_region: bool,
}

impl Default for FeatureSeqOptions {
    fn default() -> Self {
        Self {
            mode: FeatureSeqMode::Cds,
            strand_aware: true,
            flank_bp: 100,
            intron_bp: 10,
            case_by_region: true,
        }
    }
}

#[derive(Debug, Clone)]
pub struct ExtractedFeatureSeq {
    pub segments: Vec<SeqSegment>,
    pub plain_sequence: String,
    pub fasta: String,
    pub length: usize,
    pub unit: &'static str,
    pub note: Option<String>,
    pub subfeature_list: Vec<SubFeatureSeqInfo>,
}

/// Cap single extraction span to 2 Mb to keep the UI responsive on huge genes.
const MAX_EXTRACT_SPAN: u64 = 2_000_000;

/// Extract any JBrowse 2-style sequence representation (CDS, Protein, cDNA, Exons, Genomic,
/// Genomic +/- Flanks, Genomic w/ Collapsed Introns) for an annotation feature.
pub fn extract_feature_sequence(
    genome: &ReferenceGenome,
    feature: &AnnotationFeature,
    opts: &FeatureSeqOptions,
) -> Result<ExtractedFeatureSeq> {
    let chrom_len = genome
        .chrom_length(&feature.chrom)
        .ok_or_else(|| anyhow!("Chromosome '{}' not present in loaded FASTA", feature.chrom))?;

    let is_minus = opts.strand_aware && feature.strand == Strand::Minus;
    let feat_name = if feature.name.is_empty() {
        feature.id.as_str()
    } else {
        feature.name.as_str()
    };
    let strand_char = match feature.strand {
        Strand::Plus => "+",
        Strand::Minus => "-",
        Strand::Unknown => ".",
    };

    let cds_intervals = collect_cds_intervals(feature);
    let exon_intervals = collect_exon_intervals(feature);
    let subfeature_list = build_subfeature_list(feature, is_minus);

    // Choose default fallback note if CDS/Protein requested on a non-coding / BED feature
    match opts.mode {
        FeatureSeqMode::Cds => {
            if cds_intervals.is_empty() {
                return Err(anyhow!(
                    "This feature has no CDS subfeatures (switch to cDNA or Genomic mode)"
                ));
            }
            let seq = stitch_intervals(genome, &feature.chrom, &cds_intervals, is_minus)?;
            let text = String::from_utf8_lossy(&seq).into_owned();
            let header = format!(
                "{}|CDS|{}:{}-{}({})|len={}bp",
                feat_name, feature.chrom, feature.start, feature.end, strand_char, text.len()
            );
            let fasta = format_fasta(&header, &text);
            Ok(ExtractedFeatureSeq {
                length: text.len(),
                unit: "bp",
                segments: vec![SeqSegment {
                    kind: SeqSegmentKind::Cds,
                    text: text.clone(),
                }],
                plain_sequence: text,
                fasta,
                note: Some(format!("{} CDS segments stitched (5'->3')", cds_intervals.len())),
                subfeature_list,
            })
        }

        FeatureSeqMode::Protein => {
            if cds_intervals.is_empty() {
                return Err(anyhow!(
                    "This feature has no CDS subfeatures to translate into protein"
                ));
            }
            let raw_cds = stitch_intervals(genome, &feature.chrom, &cds_intervals, is_minus)?;
            // Respect GFF3/GTF phase of the 5'-most CDS segment
            let first_phase = if is_minus {
                cds_intervals.last().and_then(|s| s.phase).unwrap_or(0)
            } else {
                cds_intervals.first().and_then(|s| s.phase).unwrap_or(0)
            } as usize;
            let trimmed = if first_phase < raw_cds.len() {
                &raw_cds[first_phase..]
            } else {
                &raw_cds[..]
            };

            let mut aa = String::with_capacity(trimmed.len() / 3);
            let mut i = 0;
            while i + 3 <= trimmed.len() {
                aa.push(translate_codon(&trimmed[i..i + 3]));
                i += 3;
            }
            let header = format!(
                "{}|PROTEIN|{}:{}-{}({})|len={}aa",
                feat_name, feature.chrom, feature.start, feature.end, strand_char, aa.len()
            );
            let fasta = format_fasta(&header, &aa);
            Ok(ExtractedFeatureSeq {
                length: aa.len(),
                unit: "aa",
                segments: vec![SeqSegment {
                    kind: SeqSegmentKind::Protein,
                    text: aa.clone(),
                }],
                plain_sequence: aa,
                fasta,
                note: Some(format!(
                    "Translated from {} bp CDS (phase {})",
                    raw_cds.len(),
                    first_phase
                )),
                subfeature_list,
            })
        }

        FeatureSeqMode::Cdna => {
            if exon_intervals.is_empty() {
                // Single-interval BED/feature fallback
                let seq = fetch_oriented(genome, &feature.chrom, feature.start, feature.end, is_minus)?;
                let text = String::from_utf8_lossy(&seq).into_owned();
                let header = format!(
                    "{}|cDNA|{}:{}-{}({})|len={}bp",
                    feat_name, feature.chrom, feature.start, feature.end, strand_char, text.len()
                );
                let fasta = format_fasta(&header, &text);
                return Ok(ExtractedFeatureSeq {
                    length: text.len(),
                    unit: "bp",
                    segments: vec![SeqSegment {
                        kind: SeqSegmentKind::Exon,
                        text: text.clone(),
                    }],
                    plain_sequence: text,
                    fasta,
                    note: Some("No sub-exons; extracted full feature span".into()),
                    subfeature_list,
                });
            }

            // Build color-coded cDNA segments (5'UTR -> CDS -> 3'UTR)
            let mut segments = Vec::new();
            let mut plain = String::new();
            let ordered_exons: Vec<(u64, u64)> = if is_minus {
                exon_intervals.iter().rev().copied().collect()
            } else {
                exon_intervals.clone()
            };

            for (es, ee) in ordered_exons {
                let raw = genome.fetch_sequence(&feature.chrom, es, ee)?;
                let mut per_base_kind = vec![SeqSegmentKind::Exon; raw.len()];
                classify_region_bases(feature, es, &mut per_base_kind);

                let (oriented_bases, oriented_kinds): (Vec<u8>, Vec<SeqSegmentKind>) = if is_minus {
                    (
                        reverse_complement(&raw),
                        per_base_kind.into_iter().rev().collect(),
                    )
                } else {
                    (raw, per_base_kind)
                };

                push_classified_runs(&mut segments, &mut plain, &oriented_bases, &oriented_kinds, false);
            }

            let header = format!(
                "{}|cDNA|{}:{}-{}({})|exons={}|len={}bp",
                feat_name,
                feature.chrom,
                feature.start,
                feature.end,
                strand_char,
                exon_intervals.len(),
                plain.len()
            );
            let fasta = format_fasta(&header, &plain);
            Ok(ExtractedFeatureSeq {
                length: plain.len(),
                unit: "bp",
                segments,
                fasta,
                plain_sequence: plain,
                note: Some(format!("{} spliced exons (UTR + CDS, 5'->3')", exon_intervals.len())),
                subfeature_list,
            })
        }

        FeatureSeqMode::ExonsIndividual => {
            let intervals: Vec<(u64, u64, SeqSegmentKind, &str)> = if !exon_intervals.is_empty() {
                exon_intervals
                    .iter()
                    .map(|&(s, e)| (s, e, SeqSegmentKind::Exon, "exon"))
                    .collect()
            } else {
                vec![(feature.start, feature.end, SeqSegmentKind::Exon, "feature")]
            };
            let ordered: Vec<_> = if is_minus {
                intervals.into_iter().rev().collect()
            } else {
                intervals
            };

            let mut segments = Vec::new();
            let mut plain_parts = Vec::new();
            let mut fasta = String::new();
            let mut total_len = 0usize;

            for (idx, (s, e, kind, tag)) in ordered.iter().enumerate() {
                let seq = fetch_oriented(genome, &feature.chrom, *s, *e, is_minus)?;
                let seq_str = String::from_utf8_lossy(&seq).into_owned();
                total_len += seq_str.len();
                let hdr = format!(
                    "{}_{}{}|{}:{}-{}({})|len={}bp",
                    feat_name,
                    tag,
                    idx + 1,
                    feature.chrom,
                    s,
                    e,
                    strand_char,
                    seq_str.len()
                );
                segments.push(SeqSegment {
                    kind: SeqSegmentKind::Header,
                    text: format!(">{}\n", hdr),
                });
                segments.push(SeqSegment {
                    kind: *kind,
                    text: format!("{}\n", seq_str),
                });
                fasta.push_str(&format_fasta(&hdr, &seq_str));
                plain_parts.push(seq_str);
            }

            Ok(ExtractedFeatureSeq {
                length: total_len,
                unit: "bp",
                segments,
                plain_sequence: plain_parts.join("\n"),
                fasta,
                note: Some(format!("{} individual exons in 5'->3' order", ordered.len())),
                subfeature_list,
            })
        }

        FeatureSeqMode::Genomic
        | FeatureSeqMode::GenomicFlanked
        | FeatureSeqMode::GenomicIntronCollapsed => {
            let flank = if opts.mode == FeatureSeqMode::Genomic {
                0
            } else {
                opts.flank_bp
            };
            let fetch_start = feature.start.saturating_sub(flank).max(1);
            let fetch_end = (feature.end.saturating_add(flank)).min(chrom_len);
            let span = fetch_end.saturating_sub(fetch_start) + 1;
            if span > MAX_EXTRACT_SPAN {
                return Err(anyhow!(
                    "Genomic span ({} bp) exceeds 2 Mb preview limit; use CDS, cDNA, or Protein mode instead",
                    span
                ));
            }

            let raw = genome.fetch_sequence(&feature.chrom, fetch_start, fetch_end)?;
            let mut kinds = vec![SeqSegmentKind::Intron; raw.len()];

            // Mark flanks vs feature body
            for i in 0..raw.len() {
                let gp = fetch_start + i as u64;
                if gp < feature.start {
                    kinds[i] = if is_minus {
                        SeqSegmentKind::Downstream
                    } else {
                        SeqSegmentKind::Upstream
                    };
                } else if gp > feature.end {
                    kinds[i] = if is_minus {
                        SeqSegmentKind::Upstream
                    } else {
                        SeqSegmentKind::Downstream
                    };
                }
            }

            if feature.subfeatures.is_empty() {
                for i in 0..raw.len() {
                    let gp = fetch_start + i as u64;
                    if gp >= feature.start && gp <= feature.end {
                        kinds[i] = SeqSegmentKind::Exon;
                    }
                }
            } else {
                classify_region_bases(feature, fetch_start, &mut kinds);
            }

            let (oriented_bases, oriented_kinds): (Vec<u8>, Vec<SeqSegmentKind>) = if is_minus {
                (reverse_complement(&raw), kinds.into_iter().rev().collect())
            } else {
                (raw, kinds)
            };

            let mut segments = Vec::new();
            let mut plain = String::new();

            if opts.mode == FeatureSeqMode::GenomicIntronCollapsed {
                // Split into runs; collapse long intron runs to `intron_bp` on each side
                let keep = opts.intron_bp as usize;
                let mut i = 0;
                while i < oriented_bases.len() {
                    let k = oriented_kinds[i];
                    let mut j = i + 1;
                    while j < oriented_bases.len() && oriented_kinds[j] == k {
                        j += 1;
                    }
                    let run_len = j - i;
                    if k == SeqSegmentKind::Intron && run_len > keep * 2 + 6 {
                        if keep > 0 {
                            let left = format_run(&oriented_bases[i..i + keep], k, opts.case_by_region);
                            plain.push_str(&left);
                            segments.push(SeqSegment { kind: k, text: left });
                        }
                        let omitted = run_len - keep * 2;
                        segments.push(SeqSegment {
                            kind: SeqSegmentKind::Ellipsis,
                            text: format!("...[{omitted} bp intron]..."),
                        });
                        plain.push_str("...");
                        if keep > 0 {
                            let right =
                                format_run(&oriented_bases[j - keep..j], k, opts.case_by_region);
                            plain.push_str(&right);
                            segments.push(SeqSegment { kind: k, text: right });
                        }
                    } else {
                        let s = format_run(&oriented_bases[i..j], k, opts.case_by_region);
                        plain.push_str(&s);
                        segments.push(SeqSegment { kind: k, text: s });
                    }
                    i = j;
                }
            } else {
                push_classified_runs(
                    &mut segments,
                    &mut plain,
                    &oriented_bases,
                    &oriented_kinds,
                    opts.case_by_region,
                );
            }

            let header = format!(
                "{}|{}|{}:{}-{}({})|flank={}bp|len={}bp",
                feat_name,
                opts.mode.short_tag(),
                feature.chrom,
                fetch_start,
                fetch_end,
                strand_char,
                flank,
                plain.len()
            );
            let fasta = format_fasta(&header, &plain);
            let note = match opts.mode {
                FeatureSeqMode::Genomic => Some("Full genomic sequence with introns".into()),
                FeatureSeqMode::GenomicFlanked => {
                    Some(format!("Includes ±{} bp up/downstream flanks", flank))
                }
                FeatureSeqMode::GenomicIntronCollapsed => Some(format!(
                    "Introns collapsed to ±{} bp at splice sites (flank ±{} bp)",
                    opts.intron_bp, flank
                )),
                _ => None,
            };

            Ok(ExtractedFeatureSeq {
                length: plain.len(),
                unit: "bp",
                segments,
                fasta,
                plain_sequence: plain,
                note,
                subfeature_list,
            })
        }
    }
}

/// Extract a single subfeature's sequence + FASTA (for per-exon / per-CDS copy buttons).
pub fn extract_single_subfeature(
    genome: &ReferenceGenome,
    feature: &AnnotationFeature,
    sub: &SubFeatureSeqInfo,
    strand_aware: bool,
) -> Result<(String, String)> {
    let is_minus = strand_aware && feature.strand == Strand::Minus;
    let seq = fetch_oriented(genome, &feature.chrom, sub.start, sub.end, is_minus)?;
    let text = String::from_utf8_lossy(&seq).into_owned();
    let feat_name = if feature.name.is_empty() {
        feature.id.as_str()
    } else {
        feature.name.as_str()
    };
    let strand_char = match feature.strand {
        Strand::Plus => "+",
        Strand::Minus => "-",
        Strand::Unknown => ".",
    };
    let header = format!(
        "{}|{}|{}:{}-{}({})|len={}bp",
        feat_name,
        sub.label.replace(' ', "_"),
        feature.chrom,
        sub.start,
        sub.end,
        strand_char,
        text.len()
    );
    Ok((text.clone(), format_fasta(&header, &text)))
}

fn fetch_oriented(
    genome: &ReferenceGenome,
    chrom: &str,
    start: u64,
    end: u64,
    rev_comp: bool,
) -> Result<Vec<u8>> {
    let seq = genome.fetch_sequence(chrom, start, end)?;
    if rev_comp {
        Ok(reverse_complement(&seq))
    } else {
        Ok(seq)
    }
}

fn collect_cds_intervals(feature: &AnnotationFeature) -> Vec<SubFeature> {
    let mut cds: Vec<SubFeature> = feature
        .subfeatures
        .iter()
        .filter(|s| s.kind == SubFeatureKind::Cds)
        .cloned()
        .collect();
    // BED12 thickStart/thickEnd fallback when no explicit CDS subfeatures exist
    if cds.is_empty() {
        if let (Some(ts), Some(te)) = (feature.thick_start, feature.thick_end) {
            if te >= ts {
                let blocks: Vec<&SubFeature> = feature
                    .subfeatures
                    .iter()
                    .filter(|s| s.kind == SubFeatureKind::Block)
                    .collect();
                if blocks.is_empty() {
                    cds.push(SubFeature {
                        start: ts.max(feature.start),
                        end: te.min(feature.end),
                        kind: SubFeatureKind::Cds,
                        phase: Some(0),
                    });
                } else {
                    for b in blocks {
                        let s = b.start.max(ts);
                        let e = b.end.min(te);
                        if e >= s {
                            cds.push(SubFeature {
                                start: s,
                                end: e,
                                kind: SubFeatureKind::Cds,
                                phase: Some(0),
                            });
                        }
                    }
                }
            }
        }
    }
    cds.sort_by_key(|s| (s.start, s.end));
    cds
}

/// Collect non-overlapping merged exon intervals (using explicit `Exon`/`Block` if present,
/// otherwise merging `Utr5` + `Cds` + `Utr3` so GFFs without explicit exon rows still stitch cDNA properly).
fn collect_exon_intervals(feature: &AnnotationFeature) -> Vec<(u64, u64)> {
    let explicit: Vec<(u64, u64)> = feature
        .subfeatures
        .iter()
        .filter(|s| matches!(s.kind, SubFeatureKind::Exon | SubFeatureKind::Block))
        .map(|s| (s.start, s.end))
        .collect();

    let mut raw = if !explicit.is_empty() {
        explicit
    } else {
        feature
            .subfeatures
            .iter()
            .filter(|s| {
                matches!(
                    s.kind,
                    SubFeatureKind::Cds | SubFeatureKind::Utr5 | SubFeatureKind::Utr3
                )
            })
            .map(|s| (s.start, s.end))
            .collect()
    };

    if raw.is_empty() {
        return Vec::new();
    }
    raw.sort_by_key(|&(s, e)| (s, e));
    let mut merged: Vec<(u64, u64)> = Vec::new();
    for (s, e) in raw {
        if let Some(last) = merged.last_mut() {
            if s <= last.1 + 1 {
                last.1 = last.1.max(e);
                continue;
            }
        }
        merged.push((s, e));
    }
    merged
}

fn stitch_intervals(
    genome: &ReferenceGenome,
    chrom: &str,
    intervals: &[SubFeature],
    rev_comp: bool,
) -> Result<Vec<u8>> {
    let mut out = Vec::new();
    if rev_comp {
        for sub in intervals.iter().rev() {
            let seq = genome.fetch_sequence(chrom, sub.start, sub.end)?;
            out.extend_from_slice(&reverse_complement(&seq));
        }
    } else {
        for sub in intervals {
            let seq = genome.fetch_sequence(chrom, sub.start, sub.end)?;
            out.extend_from_slice(&seq);
        }
    }
    Ok(out)
}

/// Annotate every base in `kinds` (starting at genomic coordinate `slice_start`) with
/// Exon < UTR < CDS precedence so CDS always highlights cleanly inside exons.
fn classify_region_bases(
    feature: &AnnotationFeature,
    slice_start: u64,
    kinds: &mut [SeqSegmentKind],
) {
    let apply = |kinds: &mut [SeqSegmentKind], start: u64, end: u64, target: SeqSegmentKind| {
        let slice_end = slice_start + kinds.len() as u64 - 1;
        let s = start.max(slice_start);
        let e = end.min(slice_end);
        if e < s {
            return;
        }
        let i0 = (s - slice_start) as usize;
        let i1 = (e - slice_start) as usize;
        for cell in &mut kinds[i0..=i1] {
            *cell = target;
        }
    };

    // Pass 1: generic Exon / Block
    for sub in &feature.subfeatures {
        if matches!(sub.kind, SubFeatureKind::Exon | SubFeatureKind::Block) {
            apply(kinds, sub.start, sub.end, SeqSegmentKind::Exon);
        }
    }
    // Pass 2: UTRs
    for sub in &feature.subfeatures {
        match sub.kind {
            SubFeatureKind::Utr5 => apply(kinds, sub.start, sub.end, SeqSegmentKind::Utr5),
            SubFeatureKind::Utr3 => apply(kinds, sub.start, sub.end, SeqSegmentKind::Utr3),
            _ => {}
        }
    }
    // Pass 3: CDS (highest precedence)
    for sub in &feature.subfeatures {
        if sub.kind == SubFeatureKind::Cds {
            apply(kinds, sub.start, sub.end, SeqSegmentKind::Cds);
        }
    }
}

fn push_classified_runs(
    segments: &mut Vec<SeqSegment>,
    plain: &mut String,
    bases: &[u8],
    kinds: &[SeqSegmentKind],
    case_by_region: bool,
) {
    let mut i = 0;
    while i < bases.len() {
        let k = kinds[i];
        let mut j = i + 1;
        while j < bases.len() && kinds[j] == k {
            j += 1;
        }
        let s = format_run(&bases[i..j], k, case_by_region);
        plain.push_str(&s);
        segments.push(SeqSegment { kind: k, text: s });
        i = j;
    }
}

fn format_run(bases: &[u8], kind: SeqSegmentKind, case_by_region: bool) -> String {
    let lower_it = case_by_region
        && matches!(
            kind,
            SeqSegmentKind::Intron | SeqSegmentKind::Upstream | SeqSegmentKind::Downstream
        );
    bases
        .iter()
        .map(|&b| {
            let c = b as char;
            if lower_it {
                c.to_ascii_lowercase()
            } else {
                c.to_ascii_uppercase()
            }
        })
        .collect()
}

fn build_subfeature_list(feature: &AnnotationFeature, is_minus: bool) -> Vec<SubFeatureSeqInfo> {
    let mut subs = feature.subfeatures.clone();
    subs.sort_by_key(|s| (s.start, s.end));
    if is_minus {
        subs.reverse();
    }
    let mut exon_n = 0usize;
    let mut cds_n = 0usize;
    let mut utr5_n = 0usize;
    let mut utr3_n = 0usize;
    let mut blk_n = 0usize;

    subs.into_iter()
        .map(|s| {
            let label = match s.kind {
                SubFeatureKind::Exon => {
                    exon_n += 1;
                    format!("Exon {}", exon_n)
                }
                SubFeatureKind::Cds => {
                    cds_n += 1;
                    format!("CDS {}", cds_n)
                }
                SubFeatureKind::Utr5 => {
                    utr5_n += 1;
                    format!("5' UTR {}", utr5_n)
                }
                SubFeatureKind::Utr3 => {
                    utr3_n += 1;
                    format!("3' UTR {}", utr3_n)
                }
                SubFeatureKind::Block => {
                    blk_n += 1;
                    format!("Block {}", blk_n)
                }
            };
            SubFeatureSeqInfo {
                label,
                kind: s.kind,
                start: s.start,
                end: s.end,
                len: s.end.saturating_sub(s.start) + 1,
                phase: s.phase,
            }
        })
        .collect()
}

pub fn format_fasta(header: &str, seq: &str) -> String {
    let mut out = String::with_capacity(header.len() + seq.len() + seq.len() / 60 + 8);
    out.push('>');
    out.push_str(header);
    out.push('\n');
    let bytes = seq.as_bytes();
    for chunk in bytes.chunks(60) {
        out.push_str(&String::from_utf8_lossy(chunk));
        out.push('\n');
    }
    out
}
