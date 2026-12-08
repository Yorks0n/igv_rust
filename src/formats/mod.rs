pub mod alignment;
pub mod annotation;
pub mod signal;
pub mod variant;

use anyhow::{Result, anyhow};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

use alignment::{AlignmentDisplayOptions, AlignmentQueryResult, AlignmentSource};
use annotation::{AnnotationFeature, AnnotationSource};
use signal::{SignalBin, SignalDisplayOptions, SignalSource};
use variant::{VariantQueryResult, VariantSource};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum TrackKind {
    Alignment,
    Variant,
    Annotation,
    Signal,
}

impl TrackKind {
    pub fn badge(self) -> &'static str {
        match self {
            TrackKind::Alignment => "BAM",
            TrackKind::Variant => "VCF",
            TrackKind::Annotation => "ANN",
            TrackKind::Signal => "SIG",
        }
    }
}

pub enum TrackSource {
    Alignment(AlignmentSource),
    Variant(VariantSource),
    Annotation(AnnotationSource),
    Signal(SignalSource),
}

pub enum TrackCache {
    Empty,
    Alignment(AlignmentQueryResult),
    Variant(VariantQueryResult),
    Annotation(Vec<AnnotationFeature>),
    Signal(Vec<SignalBin>),
    Error(String),
}

pub struct Track {
    pub id: u64,
    pub name: String,
    pub path: Option<PathBuf>,
    pub kind: TrackKind,
    pub visible: bool,
    pub height: f32,
    pub custom_color: Option<[u8; 3]>,
    pub collapsed: bool,
    pub alignment_opts: AlignmentDisplayOptions,
    pub signal_opts: SignalDisplayOptions,
    pub source: TrackSource,
    pub cache: TrackCache,
}

impl Track {
    pub fn open_file(id: u64, path: &Path, fasta_path: Option<PathBuf>) -> Result<Self> {
        let lower = path.to_string_lossy().to_ascii_lowercase();
        let name = path
            .file_name()
            .and_then(|s| s.to_str())
            .unwrap_or("Track")
            .to_string();

        if lower.ends_with(".bam") {
            let src = AlignmentSource::open_bam(path)?;
            return Ok(Self::new_alignment(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".sam") {
            let src = AlignmentSource::open_sam(path)?;
            return Ok(Self::new_alignment(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".cram") {
            let src = AlignmentSource::open_cram(path, fasta_path)?;
            return Ok(Self::new_alignment(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".vcf")
            || lower.ends_with(".vcf.gz")
            || lower.ends_with(".vcf.bgz")
            || lower.ends_with(".bcf")
        {
            let src = VariantSource::open(path)?;
            return Ok(Self::new_variant(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".bw") || lower.ends_with(".bigwig") {
            let src = SignalSource::open_bigwig(path)?;
            return Ok(Self::new_signal(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".bedgraph")
            || lower.ends_with(".bedgraph.gz")
            || lower.ends_with(".bg")
            || lower.ends_with(".bg.gz")
        {
            let src = SignalSource::open_bedgraph(path)?;
            return Ok(Self::new_signal(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".bb") || lower.ends_with(".bigbed") {
            let src = AnnotationSource::open_bigbed(path)?;
            return Ok(Self::new_annotation(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".bed") || lower.ends_with(".bed.gz") || lower.ends_with(".bed.bgz") {
            let src = AnnotationSource::open_bed(path)?;
            return Ok(Self::new_annotation(id, name, Some(path.to_path_buf()), src));
        }
        if lower.ends_with(".gff")
            || lower.ends_with(".gff3")
            || lower.ends_with(".gff.gz")
            || lower.ends_with(".gff3.gz")
            || lower.ends_with(".gtf")
            || lower.ends_with(".gtf.gz")
        {
            let src = AnnotationSource::open_gff_or_gtf(path)?;
            return Ok(Self::new_annotation(id, name, Some(path.to_path_buf()), src));
        }

        Err(anyhow!(
            "Unsupported track format: '{}'. Supported: BAM, SAM, CRAM, VCF/BCF, BED, BigBed, GFF3/GTF, BigWig, BedGraph.",
            path.display()
        ))
    }

    pub fn new_alignment(
        id: u64,
        name: String,
        path: Option<PathBuf>,
        source: AlignmentSource,
    ) -> Self {
        Self {
            id,
            name,
            path,
            kind: TrackKind::Alignment,
            visible: true,
            height: 260.0,
            custom_color: None,
            collapsed: false,
            alignment_opts: AlignmentDisplayOptions::default(),
            signal_opts: SignalDisplayOptions::default(),
            source: TrackSource::Alignment(source),
            cache: TrackCache::Empty,
        }
    }

    pub fn new_variant(id: u64, name: String, path: Option<PathBuf>, source: VariantSource) -> Self {
        Self {
            id,
            name,
            path,
            kind: TrackKind::Variant,
            visible: true,
            height: 96.0,
            custom_color: None,
            collapsed: false,
            alignment_opts: AlignmentDisplayOptions::default(),
            signal_opts: SignalDisplayOptions::default(),
            source: TrackSource::Variant(source),
            cache: TrackCache::Empty,
        }
    }

    pub fn new_annotation(
        id: u64,
        name: String,
        path: Option<PathBuf>,
        source: AnnotationSource,
    ) -> Self {
        Self {
            id,
            name,
            path,
            kind: TrackKind::Annotation,
            visible: true,
            height: 110.0,
            custom_color: None,
            collapsed: false,
            alignment_opts: AlignmentDisplayOptions::default(),
            signal_opts: SignalDisplayOptions::default(),
            source: TrackSource::Annotation(source),
            cache: TrackCache::Empty,
        }
    }

    pub fn new_signal(id: u64, name: String, path: Option<PathBuf>, source: SignalSource) -> Self {
        Self {
            id,
            name,
            path,
            kind: TrackKind::Signal,
            visible: true,
            height: 84.0,
            custom_color: None,
            collapsed: false,
            alignment_opts: AlignmentDisplayOptions::default(),
            signal_opts: SignalDisplayOptions::default(),
            source: TrackSource::Signal(source),
            cache: TrackCache::Empty,
        }
    }

    pub fn refresh(&mut self, chrom: &str, start: u64, end: u64, ref_seq: &[u8]) {
        if !self.visible {
            return;
        }
        let max_reads = 4_000;
        self.cache = match &self.source {
            TrackSource::Alignment(src) => match src.query(chrom, start, end, ref_seq, max_reads) {
                Ok(res) => TrackCache::Alignment(res),
                Err(e) => TrackCache::Error(e.to_string()),
            },
            TrackSource::Variant(src) => match src.query(chrom, start, end) {
                Ok(res) => TrackCache::Variant(res),
                Err(e) => TrackCache::Error(e.to_string()),
            },
            TrackSource::Annotation(src) => match src.query(chrom, start, end) {
                Ok(res) => TrackCache::Annotation(res),
                Err(e) => TrackCache::Error(e.to_string()),
            },
            TrackSource::Signal(src) => match src.query(chrom, start, end, 1000) {
                Ok(res) => TrackCache::Signal(res),
                Err(e) => TrackCache::Error(e.to_string()),
            },
        };
    }
}
