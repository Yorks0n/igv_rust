//! Lightweight pure-Rust BLAT-like sequence alignment engine.
//!
//! Designed for interactive genomic lookup against an already-loaded `ReferenceGenome`
//! (in-memory, plain FASTA, or BGZF FASTA) with zero external index files:
//! 1. Query-indexed 2-bit k-mer seed table + L2-cache bitset filter (`O(1)` rejection).
//! 2. Streaming chunked reference scan (parallel across chromosomes when supported).
//! 3. Streaming diagonal clustering with repeat-seed throttling.
//! 4. Fast ungapped verification + Gotoh affine-gap banded Smith-Waterman refinement.
//! 5. BLAT-style multi-block spliced exon chaining with `N` intron skips.
//! 6. Asynchronous background execution with live progress & instant cancellation.

use anyhow::{Result, anyhow};
use crossbeam_channel::{Receiver, Sender, bounded};
use std::collections::HashMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::time::Instant;

use crate::core::genome::{ReferenceGenome, reverse_complement};
use crate::core::locus::{GenomicLocus, resolve_chrom_name};
use crate::formats::alignment::CigarOp;
use crate::formats::annotation::{AnnotationFeature, Strand, SubFeature, SubFeatureKind};

pub const MIN_QUERY_LEN: usize = 8;
pub const MAX_MULTI_QUERIES: usize = 16;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BlatSensitivity {
    Fast,
    Balanced,
    Sensitive,
}

impl BlatSensitivity {
    pub fn label(self) -> &'static str {
        match self {
            Self::Fast => "Fast",
            Self::Balanced => "Balanced",
            Self::Sensitive => "Sensitive",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SearchStrand {
    Both,
    Plus,
    Minus,
}

impl SearchStrand {
    pub fn label(self) -> &'static str {
        match self {
            Self::Both => "Both (+/-)",
            Self::Plus => "Forward (+)",
            Self::Minus => "Reverse (-)",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SearchScope {
    AllChromosomes,
    CurrentChromosome,
    CurrentViewportFlanked,
}

impl SearchScope {
    pub fn label(self) -> &'static str {
        match self {
            Self::AllChromosomes => "All Chroms",
            Self::CurrentChromosome => "Current Chrom",
            Self::CurrentViewportFlanked => "Viewport ±50kb",
        }
    }
}

#[derive(Debug, Clone)]
pub struct BlatOptions {
    pub sensitivity: BlatSensitivity,
    pub strand: SearchStrand,
    pub scope: SearchScope,
    pub min_identity_pct: f32,
    pub min_query_cov_pct: f32,
    /// Max intron size for BLAT-style multi-block spliced chaining (0 disables splicing).
    pub max_intron: u64,
    pub max_hits: usize,
}

impl Default for BlatOptions {
    fn default() -> Self {
        Self {
            sensitivity: BlatSensitivity::Balanced,
            strand: SearchStrand::Both,
            scope: SearchScope::AllChromosomes,
            min_identity_pct: 80.0,
            min_query_cov_pct: 50.0,
            max_intron: 250_000,
            max_hits: 200,
        }
    }
}

#[derive(Debug, Clone)]
pub struct QuerySeq {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Parse user text (plain DNA/RNA sequence or multi-FASTA) into normalized uppercase A/C/G/T/N queries.
pub fn parse_queries(input: &str) -> Result<Vec<QuerySeq>> {
    let mut queries: Vec<QuerySeq> = Vec::new();
    let mut cur_name: Option<String> = None;
    let mut cur_seq: Vec<u8> = Vec::new();

    let flush = |queries: &mut Vec<QuerySeq>, name: Option<String>, seq: &mut Vec<u8>| {
        if !seq.is_empty() {
            let idx = queries.len() + 1;
            let qname = name
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| if idx == 1 { "query".into() } else { format!("query_{idx}") });
            queries.push(QuerySeq {
                name: qname,
                seq: std::mem::take(seq),
            });
        }
    };

    for raw_line in input.lines() {
        let line = raw_line.trim();
        if line.is_empty() {
            continue;
        }
        if let Some(rest) = line.strip_prefix('>') {
            flush(&mut queries, cur_name.take(), &mut cur_seq);
            let hdr = rest.split_whitespace().next().unwrap_or("").to_string();
            cur_name = Some(hdr);
            continue;
        }
        for b in line.bytes() {
            let up = b.to_ascii_uppercase();
            match up {
                b'A' | b'C' | b'G' | b'T' | b'N' => cur_seq.push(up),
                b'U' => cur_seq.push(b'T'), // Allow RNA input transparently
                b'R' | b'Y' | b'S' | b'W' | b'K' | b'M' | b'B' | b'D' | b'H' | b'V' => {
                    cur_seq.push(b'N');
                }
                // Ignore whitespace, numbers, FASTA formatting/gap punctuation
                b' ' | b'\t' | b'-' | b'.' | b'*' | b'0'..=b'9' => {}
                _ => {}
            }
        }
    }
    flush(&mut queries, cur_name.take(), &mut cur_seq);

    if queries.is_empty() {
        return Err(anyhow!(
            "No valid DNA/RNA bases found. Paste at least {} bases (A/C/G/T/U).",
            MIN_QUERY_LEN
        ));
    }
    if queries.len() > MAX_MULTI_QUERIES {
        queries.truncate(MAX_MULTI_QUERIES);
    }
    for q in &queries {
        if q.seq.len() < MIN_QUERY_LEN {
            return Err(anyhow!(
                "Query '{}' is too short ({} bp; minimum is {} bp).",
                q.name,
                q.seq.len(),
                MIN_QUERY_LEN
            ));
        }
        if q.seq.iter().all(|&b| b == b'N') {
            return Err(anyhow!("Query '{}' contains only ambiguous N bases.", q.name));
        }
    }
    Ok(queries)
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlatBlock {
    /// 1-based inclusive genomic start
    pub ref_start: u64,
    /// 1-based inclusive genomic end
    pub ref_end: u64,
    /// 1-based inclusive query start (in oriented query coordinates, 5'->3' along genomic +)
    pub q_oriented_start: usize,
    /// 1-based inclusive query end (in oriented query coordinates)
    pub q_oriented_end: usize,
}

#[derive(Debug, Clone)]
pub struct BlatMismatch {
    pub ref_pos: u64,
    /// Base on the genomic (+) strand (query base for + hits, revcomp query base for - hits)
    pub query_base: u8,
    pub ref_base: u8,
}

#[derive(Debug, Clone)]
pub struct BlatHit {
    pub id: usize,
    pub query_index: usize,
    pub query_name: String,
    pub query_len: usize,
    pub chrom: String,
    /// 1-based inclusive genomic start
    pub start: u64,
    /// 1-based inclusive genomic end
    pub end: u64,
    pub strand: Strand,
    /// 1-based inclusive start in original query (5'->3')
    pub q_start: usize,
    /// 1-based inclusive end in original query (5'->3')
    pub q_end: usize,
    /// 0-based start offset in oriented query (`Q` for +, `revcomp(Q)` for -)
    pub q_oriented_start0: usize,
    pub score: i32,
    pub matches: usize,
    pub mismatches: usize,
    pub insertions: usize,
    pub deletions: usize,
    pub gap_opens: usize,
    pub identity_pct: f32,
    pub query_cov_pct: f32,
    pub cigar: Vec<CigarOp>,
    pub blocks: Vec<BlatBlock>,
    pub mismatch_positions: Vec<BlatMismatch>,
}

impl BlatHit {
    pub fn locus(&self) -> GenomicLocus {
        GenomicLocus::new(self.chrom.clone(), self.start, self.end)
    }

    pub fn genomic_span(&self) -> u64 {
        self.end.saturating_sub(self.start) + 1
    }

    pub fn cigar_string(&self) -> String {
        self.cigar.iter().map(|op| op.to_short_string()).collect()
    }

    pub fn is_exact(&self) -> bool {
        self.mismatches == 0
            && self.insertions == 0
            && self.deletions == 0
            && self.matches == self.query_len
    }

    pub fn strand_char(&self) -> char {
        match self.strand {
            Strand::Plus => '+',
            Strand::Minus => '-',
            Strand::Unknown => '.',
        }
    }

    /// Convert this BLAT hit into an IGV `AnnotationFeature` (for pinning as a permanent track).
    pub fn to_annotation_feature(&self, rank_1based: usize) -> AnnotationFeature {
        let subfeatures = if self.blocks.len() > 1 {
            self.blocks
                .iter()
                .map(|b| SubFeature {
                    start: b.ref_start,
                    end: b.ref_end,
                    kind: SubFeatureKind::Exon,
                    phase: None,
                })
                .collect()
        } else {
            Vec::new()
        };
        let rgb = match self.strand {
            Strand::Plus => Some([16, 152, 118]),
            Strand::Minus => Some([59, 116, 214]),
            Strand::Unknown => Some([140, 140, 150]),
        };
        AnnotationFeature {
            id: format!("blat_{}_{}", self.query_name, rank_1based),
            name: format!(
                "#{} {} ({:.1}%)",
                rank_1based, self.query_name, self.identity_pct
            ),
            chrom: self.chrom.clone(),
            start: self.start,
            end: self.end,
            strand: self.strand,
            score: Some(self.score as f32),
            feature_type: "BLAT_hit".into(),
            thick_start: None,
            thick_end: None,
            rgb,
            subfeatures,
            attributes: vec![
                ("query".into(), self.query_name.clone()),
                ("identity".into(), format!("{:.2}%", self.identity_pct)),
                ("query_cov".into(), format!("{:.2}%", self.query_cov_pct)),
                ("score".into(), self.score.to_string()),
                ("cigar".into(), self.cigar_string()),
                (
                    "query_span".into(),
                    format!("{}-{}/{}", self.q_start, self.q_end, self.query_len),
                ),
            ],
        }
    }
}

#[derive(Debug, Clone)]
pub struct BlatProgress {
    pub scanned_chroms: usize,
    pub total_chroms: usize,
    pub current_chrom: String,
    pub scanned_bp: u64,
    pub total_bp: u64,
    pub hits_so_far: usize,
}

#[derive(Debug, Clone)]
pub struct BlatSearchResult {
    pub queries: Vec<QuerySeq>,
    pub hits: Vec<BlatHit>,
    pub elapsed_ms: f64,
    pub total_bp_scanned: u64,
    pub chroms_scanned: usize,
    pub cancelled: bool,
    pub truncated_hits: bool,
}

/// Pairwise alignment row for rich display in the BLAT detail pane.
#[derive(Debug, Clone)]
pub struct PairwiseRow {
    pub q_label_start: usize,
    pub q_label_end: usize,
    pub r_label_start: u64,
    pub r_label_end: u64,
    pub query_chars: String,
    pub mid_chars: String,
    pub ref_chars: String,
    pub is_intron_break: Option<u64>,
}

#[derive(Debug, Clone)]
pub struct PairwiseAlignment {
    pub rows: Vec<PairwiseRow>,
    pub plain_text: String,
}

/// Build a wrapped, coordinate-labeled pairwise alignment for any `BlatHit` on demand.
pub fn build_pairwise_alignment(
    genome: &ReferenceGenome,
    hit: &BlatHit,
    query_seq: &[u8],
    wrap_width: usize,
) -> Result<PairwiseAlignment> {
    let wrap = wrap_width.clamp(30, 120);
    let oriented_q: Vec<u8> = if hit.strand == Strand::Minus {
        reverse_complement(query_seq)
    } else {
        query_seq.to_vec()
    };

    let mut rows: Vec<PairwiseRow> = Vec::new();
    let mut rpos = hit.start;
    let mut qidx = hit.q_oriented_start0;
    let mut cur_q = String::with_capacity(wrap);
    let mut cur_m = String::with_capacity(wrap);
    let mut cur_r = String::with_capacity(wrap);
    let mut row_q_start = qidx;
    let mut row_q_end = qidx;
    let mut row_r_start = rpos;
    let mut row_r_end = rpos;
    let mut row_has_q = false;
    let mut row_has_r = false;

    let orig_q_pos = |oriented0: usize| -> usize {
        if hit.strand == Strand::Minus {
            hit.query_len.saturating_sub(oriented0)
        } else {
            oriented0 + 1
        }
    };

    let flush_row = |rows: &mut Vec<PairwiseRow>,
                     cur_q: &mut String,
                     cur_m: &mut String,
                     cur_r: &mut String,
                     row_q_start: usize,
                     row_q_end: usize,
                     row_r_start: u64,
                     row_r_end: u64,
                     has_q: &mut bool,
                     has_r: &mut bool| {
        if cur_q.is_empty() {
            return;
        }
        rows.push(PairwiseRow {
            q_label_start: if *has_q { orig_q_pos(row_q_start) } else { 0 },
            q_label_end: if *has_q { orig_q_pos(row_q_end) } else { 0 },
            r_label_start: if *has_r { row_r_start } else { 0 },
            r_label_end: if *has_r { row_r_end } else { 0 },
            query_chars: std::mem::take(cur_q),
            mid_chars: std::mem::take(cur_m),
            ref_chars: std::mem::take(cur_r),
            is_intron_break: None,
        });
        *has_q = false;
        *has_r = false;
    };

    // Fetch each aligned block's reference bases (avoids fetching huge 200kb introns!).
    let mut block_ref_cache: Vec<(u64, Vec<u8>)> = Vec::with_capacity(hit.blocks.len());
    for blk in &hit.blocks {
        let seq = genome.fetch_sequence(&hit.chrom, blk.ref_start, blk.ref_end)?;
        block_ref_cache.push((blk.ref_start, seq));
    }

    let ref_base_at = |pos: u64| -> u8 {
        for (bs, seq) in &block_ref_cache {
            if pos >= *bs && pos < *bs + seq.len() as u64 {
                return seq[(pos - *bs) as usize];
            }
        }
        b'N'
    };

    for &op in &hit.cigar {
        match op {
            CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) => {
                for _ in 0..n {
                    let qb = oriented_q.get(qidx).copied().unwrap_or(b'N');
                    let rb = ref_base_at(rpos);
                    if !row_has_q {
                        row_q_start = qidx;
                        row_has_q = true;
                    }
                    row_q_end = qidx;
                    if !row_has_r {
                        row_r_start = rpos;
                        row_has_r = true;
                    }
                    row_r_end = rpos;
                    cur_q.push(qb as char);
                    cur_r.push(rb as char);
                    cur_m.push(if qb == rb && qb != b'N' { '|' } else { '.' });
                    qidx += 1;
                    rpos += 1;
                    if cur_q.len() >= wrap {
                        flush_row(
                            &mut rows,
                            &mut cur_q,
                            &mut cur_m,
                            &mut cur_r,
                            row_q_start,
                            row_q_end,
                            row_r_start,
                            row_r_end,
                            &mut row_has_q,
                            &mut row_has_r,
                        );
                    }
                }
            }
            CigarOp::Ins(n) => {
                for _ in 0..n {
                    let qb = oriented_q.get(qidx).copied().unwrap_or(b'N');
                    if !row_has_q {
                        row_q_start = qidx;
                        row_has_q = true;
                    }
                    row_q_end = qidx;
                    cur_q.push(qb as char);
                    cur_m.push(' ');
                    cur_r.push('-');
                    qidx += 1;
                    if cur_q.len() >= wrap {
                        flush_row(
                            &mut rows,
                            &mut cur_q,
                            &mut cur_m,
                            &mut cur_r,
                            row_q_start,
                            row_q_end,
                            row_r_start,
                            row_r_end,
                            &mut row_has_q,
                            &mut row_has_r,
                        );
                    }
                }
            }
            CigarOp::Del(n) => {
                for _ in 0..n {
                    let rb = ref_base_at(rpos);
                    if !row_has_r {
                        row_r_start = rpos;
                        row_has_r = true;
                    }
                    row_r_end = rpos;
                    cur_q.push('-');
                    cur_m.push(' ');
                    cur_r.push(rb as char);
                    rpos += 1;
                    if cur_q.len() >= wrap {
                        flush_row(
                            &mut rows,
                            &mut cur_q,
                            &mut cur_m,
                            &mut cur_r,
                            row_q_start,
                            row_q_end,
                            row_r_start,
                            row_r_end,
                            &mut row_has_q,
                            &mut row_has_r,
                        );
                    }
                }
            }
            CigarOp::Skip(n) => {
                flush_row(
                    &mut rows,
                    &mut cur_q,
                    &mut cur_m,
                    &mut cur_r,
                    row_q_start,
                    row_q_end,
                    row_r_start,
                    row_r_end,
                    &mut row_has_q,
                    &mut row_has_r,
                );
                let intron_start = rpos;
                let intron_end = rpos + n as u64 - 1;
                rows.push(PairwiseRow {
                    q_label_start: 0,
                    q_label_end: 0,
                    r_label_start: intron_start,
                    r_label_end: intron_end,
                    query_chars: String::new(),
                    mid_chars: String::new(),
                    ref_chars: String::new(),
                    is_intron_break: Some(n as u64),
                });
                rpos += n as u64;
            }
            CigarOp::SoftClip(n) => {
                qidx += n as usize;
            }
            CigarOp::HardClip(_) | CigarOp::Pad(_) => {}
        }
    }
    flush_row(
        &mut rows,
        &mut cur_q,
        &mut cur_m,
        &mut cur_r,
        row_q_start,
        row_q_end,
        row_r_start,
        row_r_end,
        &mut row_has_q,
        &mut row_has_r,
    );

    let mut plain = format!(
        "Query: {} ({} bp)  Hit: {}:{}-{} ({})  Score: {}  Identity: {:.1}%  Coverage: {:.1}%  CIGAR: {}\n\n",
        hit.query_name,
        hit.query_len,
        hit.chrom,
        hit.start,
        hit.end,
        hit.strand_char(),
        hit.score,
        hit.identity_pct,
        hit.query_cov_pct,
        hit.cigar_string()
    );
    for row in &rows {
        if let Some(intron_bp) = row.is_intron_break {
            plain.push_str(&format!(
                "  --- [ Intron / Splice Skip: {} bp ({}:{}-{}) ] ---\n\n",
                intron_bp, hit.chrom, row.r_label_start, row.r_label_end
            ));
        } else {
            plain.push_str(&format!(
                "Qry({:}) {:>8} {} {}\n",
                hit.strand_char(),
                row.q_label_start,
                row.query_chars,
                row.q_label_end
            ));
            plain.push_str(&format!("                {}\n", row.mid_chars));
            plain.push_str(&format!(
                "Ref(+) {:>8} {} {}\n\n",
                row.r_label_start, row.ref_chars, row.r_label_end
            ));
        }
    }

    Ok(PairwiseAlignment {
        rows,
        plain_text: plain,
    })
}

// =============================================================================
// Async Background Runner
// =============================================================================

pub enum BlatEvent {
    Progress(BlatProgress),
    Done(Result<BlatSearchResult, String>),
}

pub struct BlatJobHandle {
    rx: Receiver<BlatEvent>,
    cancelled: Arc<AtomicBool>,
    pub latest_progress: Option<BlatProgress>,
}

impl BlatJobHandle {
    pub fn cancel(&self) {
        self.cancelled.store(true, Ordering::Release);
    }

    pub fn poll(&mut self) -> Option<Result<BlatSearchResult, String>> {
        let mut final_res = None;
        while let Ok(ev) = self.rx.try_recv() {
            match ev {
                BlatEvent::Progress(p) => self.latest_progress = Some(p),
                BlatEvent::Done(res) => final_res = Some(res),
            }
        }
        final_res
    }
}

/// Launch a non-blocking BLAT search in a background thread.
pub fn spawn_blat_search(
    genome: Arc<ReferenceGenome>,
    raw_input: String,
    opts: BlatOptions,
    current_locus: GenomicLocus,
    repaint_ctx: Option<egui::Context>,
) -> BlatJobHandle {
    let (tx, rx) = bounded::<BlatEvent>(32);
    let cancelled = Arc::new(AtomicBool::new(false));
    let cancel_bg = cancelled.clone();

    std::thread::spawn(move || {
        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            run_blat_search_inner(
                &genome,
                &raw_input,
                &opts,
                &current_locus,
                &cancel_bg,
                Some(&tx),
                repaint_ctx.as_ref(),
            )
        }))
        .unwrap_or_else(|_| Err(anyhow!("Alignment worker panicked")))
        .map_err(|e| format!("{e:#}"));

        let _ = tx.send(BlatEvent::Done(res));
        if let Some(ctx) = repaint_ctx {
            ctx.request_repaint();
        }
    });

    BlatJobHandle {
        rx,
        cancelled,
        latest_progress: None,
    }
}

/// Synchronous BLAT search entry point (great for unit/integration tests and benchmarks).
pub fn run_blat_search(
    genome: &ReferenceGenome,
    raw_input: &str,
    opts: &BlatOptions,
    current_locus: &GenomicLocus,
) -> Result<BlatSearchResult> {
    let cancelled = AtomicBool::new(false);
    run_blat_search_inner(genome, raw_input, opts, current_locus, &cancelled, None, None)
}

// =============================================================================
// Core Seed-Chain-Align Implementation
// =============================================================================

#[inline]
fn base_to_2bit(b: u8) -> Option<u32> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

fn choose_seed_params(query_len: usize, sensitivity: BlatSensitivity) -> (usize, usize) {
    let k = match sensitivity {
        BlatSensitivity::Fast => match query_len {
            0..=11 => query_len.max(6),
            12..=18 => 8,
            19..=28 => 10,
            29..=44 => 11,
            _ => 12,
        },
        BlatSensitivity::Balanced => match query_len {
            0..=11 => query_len.clamp(6, 8),
            12..=18 => 7,
            19..=28 => 9,
            29..=44 => 10,
            45..=179 => 11,
            _ => 12,
        },
        BlatSensitivity::Sensitive => match query_len {
            0..=11 => query_len.clamp(6, 7),
            12..=18 => 7,
            19..=28 => 8,
            29..=44 => 9,
            _ => 10,
        },
    };
    let k = k.clamp(6, 12).min(query_len);
    let step = if query_len <= 400 {
        1
    } else {
        match sensitivity {
            BlatSensitivity::Fast => 3,
            BlatSensitivity::Balanced => 2,
            BlatSensitivity::Sensitive => 1,
        }
    };
    (k, step)
}

#[derive(Clone, Copy)]
struct SeedOcc {
    q_pos: u32,
    is_minus: bool,
}

struct QuerySeedIndex {
    k: usize,
    mask: u32,
    bitset: Vec<u64>,
    /// Map from 2-bit k-mer code -> dense index into `postings`
    lookup: HashMap<u32, u32>,
    postings: Vec<Vec<SeedOcc>>,
    query_plus: Vec<u8>,
    query_minus: Vec<u8>,
    query_index: usize,
    query_name: String,
}

impl QuerySeedIndex {
    fn build(query_index: usize, q: &QuerySeq, opts: &BlatOptions) -> Self {
        let (k, step) = choose_seed_params(q.seq.len(), opts.sensitivity);
        let mask = ((1u64 << (2 * k)) - 1) as u32;
        let bitset_words = (1usize << (2 * k)).div_ceil(64);
        let mut bitset = vec![0u64; bitset_words];
        let mut lookup: HashMap<u32, u32> = HashMap::new();
        let mut postings: Vec<Vec<SeedOcc>> = Vec::new();

        let query_plus = q.seq.clone();
        let query_minus = reverse_complement(&q.seq);

        let mut index_strand = |seq: &[u8], is_minus: bool| {
            let mut code = 0u32;
            let mut valid = 0usize;
            for (pos, &b) in seq.iter().enumerate() {
                if let Some(bits) = base_to_2bit(b) {
                    code = ((code << 2) | bits) & mask;
                    valid += 1;
                    if valid >= k {
                        let start_pos = pos + 1 - k;
                        if start_pos % step == 0 || start_pos + k == seq.len() {
                            bitset[(code >> 6) as usize] |= 1u64 << (code & 63);
                            let idx = match lookup.get(&code) {
                                Some(&i) => i as usize,
                                None => {
                                    let i = postings.len() as u32;
                                    lookup.insert(code, i);
                                    postings.push(Vec::new());
                                    i as usize
                                }
                            };
                            // Cap repetitive k-mers within the query itself
                            if postings[idx].len() < 16 {
                                postings[idx].push(SeedOcc {
                                    q_pos: start_pos as u32,
                                    is_minus,
                                });
                            }
                        }
                    }
                } else {
                    valid = 0;
                    code = 0;
                }
            }
        };

        if matches!(opts.strand, SearchStrand::Both | SearchStrand::Plus) {
            index_strand(&query_plus, false);
        }
        if matches!(opts.strand, SearchStrand::Both | SearchStrand::Minus) {
            index_strand(&query_minus, true);
        }

        Self {
            k,
            mask,
            bitset,
            lookup,
            postings,
            query_plus,
            query_minus,
            query_index,
            query_name: q.name.clone(),
        }
    }

    fn query_len(&self) -> usize {
        self.query_plus.len()
    }
}

#[derive(Clone, Debug)]
struct SeedCluster {
    is_minus: bool,
    diag_min: i64,
    diag_max: i64,
    ref_max: u64,
    q_min: u32,
    q_max: u32,
    last_q_end: u32,
    unique_q_bp: u32,
    seed_count: u32,
}

#[derive(Clone, Debug)]
struct RefinedBlock {
    ref_start: u64,
    ref_end: u64,
    /// 0-based inclusive start & exclusive end in oriented query
    q_start0: usize,
    q_end0_excl: usize,
    score: i32,
    matches: usize,
    mismatches: usize,
    insertions: usize,
    deletions: usize,
    gap_opens: usize,
    cigar: Vec<CigarOp>,
    mismatch_positions: Vec<BlatMismatch>,
}

fn run_blat_search_inner(
    genome: &ReferenceGenome,
    raw_input: &str,
    opts: &BlatOptions,
    current_locus: &GenomicLocus,
    cancelled: &AtomicBool,
    progress_tx: Option<&Sender<BlatEvent>>,
    repaint_ctx: Option<&egui::Context>,
) -> Result<BlatSearchResult> {
    let t0 = Instant::now();
    if !genome.has_sequence() || genome.chromosomes.is_empty() {
        return Err(anyhow!(
            "No reference FASTA sequence is loaded. Open a FASTA file or load the Demo dataset first."
        ));
    }

    let queries = parse_queries(raw_input)?;
    let targets = resolve_search_targets(genome, opts.scope, current_locus)?;
    if targets.is_empty() {
        return Err(anyhow!("No target chromosomes available in reference."));
    }

    let total_chroms = targets.len();
    let total_bp: u64 = targets
        .iter()
        .map(|(_, s, e)| e.saturating_sub(*s) + 1)
        .sum();

    let indices: Vec<QuerySeedIndex> = queries
        .iter()
        .enumerate()
        .map(|(qi, q)| QuerySeedIndex::build(qi, q, opts))
        .collect();

    let scanned_chroms = AtomicUsize::new(0);
    let scanned_bp = AtomicU64::new(0);
    let hits_so_far = AtomicUsize::new(0);

    let emit_progress = |chrom_name: &str| {
        if let Some(tx) = progress_tx {
            let _ = tx.try_send(BlatEvent::Progress(BlatProgress {
                scanned_chroms: scanned_chroms.load(Ordering::Relaxed),
                total_chroms,
                current_chrom: chrom_name.to_string(),
                scanned_bp: scanned_bp.load(Ordering::Relaxed),
                total_bp,
                hits_so_far: hits_so_far.load(Ordering::Relaxed),
            }));
            if let Some(ctx) = repaint_ctx {
                ctx.request_repaint();
            }
        }
    };

    emit_progress(&targets[0].0);

    let mut all_hits: Vec<BlatHit> = Vec::new();
    let use_parallel = genome.supports_parallel_scan() && targets.len() > 1;

    if use_parallel {
        let workers = std::thread::available_parallelism()
            .map_or(2, usize::from)
            .clamp(2, 4)
            .min(targets.len());
        let next_idx = AtomicUsize::new(0);
        let hits_mutex = std::sync::Mutex::new(Vec::<BlatHit>::new());

        std::thread::scope(|scope| {
            for _ in 0..workers {
                scope.spawn(|| {
                    while !cancelled.load(Ordering::Acquire) {
                        let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                        if idx >= targets.len() {
                            break;
                        }
                        let (ref chrom, start, end) = targets[idx];
                        let mut chrom_hits = Vec::new();
                        for qidx in &indices {
                            if cancelled.load(Ordering::Acquire) {
                                break;
                            }
                            if let Ok(mut h) =
                                search_chrom_for_query(genome, chrom, start, end, qidx, opts, cancelled)
                            {
                                chrom_hits.append(&mut h);
                            }
                        }
                        let added = chrom_hits.len();
                        if added > 0 {
                            hits_so_far.fetch_add(added, Ordering::Relaxed);
                            if let Ok(mut guard) = hits_mutex.lock() {
                                guard.extend(chrom_hits);
                            }
                        }
                        scanned_chroms.fetch_add(1, Ordering::Relaxed);
                        scanned_bp.fetch_add(end.saturating_sub(start) + 1, Ordering::Relaxed);
                        emit_progress(chrom);
                    }
                });
            }
        });
        all_hits = hits_mutex.into_inner().unwrap_or_default();
    } else {
        for (chrom, start, end) in &targets {
            if cancelled.load(Ordering::Acquire) {
                break;
            }
            for qidx in &indices {
                if cancelled.load(Ordering::Acquire) {
                    break;
                }
                let mut h = search_chrom_for_query(
                    genome,
                    chrom,
                    *start,
                    *end,
                    qidx,
                    opts,
                    cancelled,
                )?;
                hits_so_far.fetch_add(h.len(), Ordering::Relaxed);
                all_hits.append(&mut h);
            }
            scanned_chroms.fetch_add(1, Ordering::Relaxed);
            scanned_bp.fetch_add(end.saturating_sub(*start) + 1, Ordering::Relaxed);
            emit_progress(chrom);
        }
    }

    // Global ranking: highest score -> highest identity -> highest coverage -> chrom -> start
    all_hits.sort_by(|a, b| {
        b.score
            .cmp(&a.score)
            .then_with(|| {
                b.identity_pct
                    .partial_cmp(&a.identity_pct)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| {
                b.query_cov_pct
                    .partial_cmp(&a.query_cov_pct)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| a.start.cmp(&b.start))
    });

    let truncated_hits = all_hits.len() > opts.max_hits;
    if truncated_hits {
        all_hits.truncate(opts.max_hits);
    }
    for (i, hit) in all_hits.iter_mut().enumerate() {
        hit.id = i;
    }

    Ok(BlatSearchResult {
        queries,
        hits: all_hits,
        elapsed_ms: t0.elapsed().as_secs_f64() * 1000.0,
        total_bp_scanned: scanned_bp.load(Ordering::Relaxed),
        chroms_scanned: scanned_chroms.load(Ordering::Relaxed),
        cancelled: cancelled.load(Ordering::Acquire),
        truncated_hits,
    })
}

fn resolve_search_targets(
    genome: &ReferenceGenome,
    scope: SearchScope,
    current_locus: &GenomicLocus,
) -> Result<Vec<(String, u64, u64)>> {
    match scope {
        SearchScope::AllChromosomes => Ok(genome
            .chromosomes
            .iter()
            .filter(|c| c.length > 0)
            .map(|c| (c.name.clone(), 1, c.length))
            .collect()),
        SearchScope::CurrentChromosome => {
            if let Some(resolved) = resolve_chrom_name(&current_locus.chrom, &genome.chromosomes) {
                if let Some(len) = genome.chrom_length(&resolved) {
                    return Ok(vec![(resolved, 1, len)]);
                }
            }
            // Fallback to first chromosome
            Ok(genome
                .chromosomes
                .first()
                .map(|c| vec![(c.name.clone(), 1, c.length)])
                .unwrap_or_default())
        }
        SearchScope::CurrentViewportFlanked => {
            if let Some(resolved) = resolve_chrom_name(&current_locus.chrom, &genome.chromosomes) {
                if let Some(len) = genome.chrom_length(&resolved) {
                    let s = current_locus.start.saturating_sub(50_000).max(1);
                    let e = current_locus.end.saturating_add(50_000).min(len);
                    return Ok(vec![(resolved, s, e)]);
                }
            }
            Ok(genome
                .chromosomes
                .first()
                .map(|c| vec![(c.name.clone(), 1, c.length)])
                .unwrap_or_default())
        }
    }
}

fn search_chrom_for_query(
    genome: &ReferenceGenome,
    chrom: &str,
    range_start: u64,
    range_end: u64,
    qidx: &QuerySeedIndex,
    opts: &BlatOptions,
    cancelled: &AtomicBool,
) -> Result<Vec<BlatHit>> {
    let qlen = qidx.query_len();
    let k = qidx.k;
    let diag_tol = (qlen / 10).clamp(8, 48) as i64;
    let cluster_gap = (qlen as u64 + 48).min(256);

    // Minimum seed bases required before promoting a cluster to banded DP refinement.
    let min_seed_bp: u32 = if qlen <= 24 {
        k as u32
    } else if opts.max_intron > 0 {
        // Allow short exons (~20 bp) to survive for spliced multi-exon chaining!
        (k as u32 + 2).min((qlen as u32 / 3).max(k as u32))
    } else {
        ((qlen as f32 * (opts.min_query_cov_pct / 100.0) * 0.25) as u32)
            .max(k as u32)
            .min(qlen as u32)
    };

    let mut active_plus: Vec<SeedCluster> = Vec::new();
    let mut active_minus: Vec<SeedCluster> = Vec::new();
    let mut candidates: Vec<SeedCluster> = Vec::new();

    let flush_expired = |active: &mut Vec<SeedCluster>,
                         cur_ref: u64,
                         candidates: &mut Vec<SeedCluster>| {
        let mut i = 0;
        while i < active.len() {
            if active[i].ref_max + cluster_gap < cur_ref {
                let c = active.swap_remove(i);
                if c.unique_q_bp >= min_seed_bp {
                    candidates.push(c);
                }
            } else {
                i += 1;
            }
        }
    };

    let push_hit = |active: &mut Vec<SeedCluster>,
                    is_minus: bool,
                    ref_pos: u64,
                    q_pos: u32,
                    candidates: &mut Vec<SeedCluster>| {
        let diag = ref_pos as i64 - q_pos as i64;
        let q_end = q_pos + k as u32;
        let ref_end = ref_pos + k as u64 - 1;

        // Try attaching to an active collinear cluster
        let mut best_ci: Option<usize> = None;
        let mut best_dd = i64::MAX;
        for (ci, c) in active.iter().enumerate() {
            if ref_pos <= c.ref_max + cluster_gap {
                let d_lo = c.diag_min - diag_tol;
                let d_hi = c.diag_max + diag_tol;
                if diag >= d_lo && diag <= d_hi && q_pos + (k as u32) >= c.q_min {
                    let dd = (diag - (c.diag_min + c.diag_max) / 2).abs();
                    if dd < best_dd {
                        best_dd = dd;
                        best_ci = Some(ci);
                    }
                }
            }
        }

        if let Some(ci) = best_ci {
            let c = &mut active[ci];
            c.diag_min = c.diag_min.min(diag);
            c.diag_max = c.diag_max.max(diag);
            c.ref_max = c.ref_max.max(ref_end);
            c.q_min = c.q_min.min(q_pos);
            c.q_max = c.q_max.max(q_end);
            if q_end > c.last_q_end {
                let add = if q_pos >= c.last_q_end {
                    k as u32
                } else {
                    q_end - c.last_q_end
                };
                c.unique_q_bp += add;
                c.last_q_end = q_end;
            }
            c.seed_count += 1;
        } else {
            // Retire stale clusters if active list grows
            if active.len() >= 32 {
                flush_expired(active, ref_pos, candidates);
            }
            if active.len() < 256 {
                active.push(SeedCluster {
                    is_minus,
                    diag_min: diag,
                    diag_max: diag,
                    ref_max: ref_end,
                    q_min: q_pos,
                    q_max: q_end,
                    last_q_end: q_end,
                    unique_q_bp: k as u32,
                    seed_count: 1,
                });
            }
        }
    };

    let chunk_size = 1_048_576usize;
    let overlap = (qlen + 128).min(32_768);
    let mut kmer_chunk_hits = vec![0u32; qidx.postings.len()];
    let mut prev_chunk_end = 0u64;

    genome.stream_chromosome_chunks(
        chrom,
        range_start,
        range_end,
        chunk_size,
        overlap,
        cancelled,
        |chunk_start, slice| {
            kmer_chunk_hits.fill(0);
            let mut code = 0u32;
            let mut valid = 0usize;
            let bitset = &qidx.bitset;
            let mask = qidx.mask;

            for (i, &b) in slice.iter().enumerate() {
                if let Some(bits) = base_to_2bit(b) {
                    code = ((code << 2) | bits) & mask;
                    valid += 1;
                    if valid >= k {
                        if (bitset[(code >> 6) as usize] & (1u64 << (code & 63))) != 0 {
                            let ref_pos = chunk_start + (i + 1 - k) as u64;
                            // Skip already-scanned positions in overlap region
                            if ref_pos <= prev_chunk_end {
                                continue;
                            }
                            if let Some(&pid) = qidx.lookup.get(&code) {
                                let p = pid as usize;
                                // Throttle hyper-repetitive seeds within a 1 Mb chunk
                                kmer_chunk_hits[p] = kmer_chunk_hits[p].saturating_add(1);
                                if kmer_chunk_hits[p] > 4096 {
                                    continue;
                                }
                                for occ in &qidx.postings[p] {
                                    if occ.is_minus {
                                        push_hit(
                                            &mut active_minus,
                                            true,
                                            ref_pos,
                                            occ.q_pos,
                                            &mut candidates,
                                        );
                                    } else {
                                        push_hit(
                                            &mut active_plus,
                                            false,
                                            ref_pos,
                                            occ.q_pos,
                                            &mut candidates,
                                        );
                                    }
                                }
                            }
                        }
                    }
                } else {
                    valid = 0;
                    code = 0;
                }
            }

            let chunk_end = chunk_start + slice.len() as u64 - 1;
            prev_chunk_end = prev_chunk_end.max(chunk_end.saturating_sub(k.saturating_sub(1) as u64));

            // Keep candidate pool bounded per chromosome so huge repetitive genomes stay snappy
            if candidates.len() > 2400 {
                candidates.sort_by(|a, b| {
                    b.unique_q_bp
                        .cmp(&a.unique_q_bp)
                        .then_with(|| b.seed_count.cmp(&a.seed_count))
                });
                candidates.truncate(800);
            }
            Ok(())
        },
    )?;

    if cancelled.load(Ordering::Acquire) {
        return Ok(Vec::new());
    }

    // Flush remaining active clusters
    for c in active_plus.into_iter().chain(active_minus.into_iter()) {
        if c.unique_q_bp >= min_seed_bp {
            candidates.push(c);
        }
    }
    if candidates.is_empty() {
        return Ok(Vec::new());
    }

    // Sort candidate clusters by covered query bases and cap refinement count per chromosome
    candidates.sort_by(|a, b| {
        b.unique_q_bp
            .cmp(&a.unique_q_bp)
            .then_with(|| b.seed_count.cmp(&a.seed_count))
    });
    let max_refine = (opts.max_hits * 3).clamp(150, 600);
    candidates.truncate(max_refine);

    let chrom_len = genome.chrom_length(chrom).unwrap_or(range_end);
    let mut refined_plus: Vec<RefinedBlock> = Vec::new();
    let mut refined_minus: Vec<RefinedBlock> = Vec::new();

    for cand in &candidates {
        if cancelled.load(Ordering::Acquire) {
            return Ok(Vec::new());
        }
        let q_seq = if cand.is_minus {
            &qidx.query_minus
        } else {
            &qidx.query_plus
        };
        if let Some(blk) = refine_candidate_block(genome, chrom, chrom_len, cand, q_seq) {
            if cand.is_minus {
                refined_minus.push(blk);
            } else {
                refined_plus.push(blk);
            }
        }
    }

    let mut chrom_hits = Vec::new();
    for (is_minus, blocks) in [(false, refined_plus), (true, refined_minus)] {
        if blocks.is_empty() {
            continue;
        }
        let mut strand_hits = assemble_and_filter_hits(
            genome,
            chrom,
            is_minus,
            blocks,
            qidx,
            opts,
        );
        chrom_hits.append(&mut strand_hits);
    }

    Ok(chrom_hits)
}

fn refine_candidate_block(
    genome: &ReferenceGenome,
    chrom: &str,
    chrom_len: u64,
    cand: &SeedCluster,
    oriented_q: &[u8],
) -> Option<RefinedBlock> {
    let qlen = oriented_q.len();
    // Choose query slice: full query for short/medium queries or mostly-covered clusters,
    // or local cluster span + generous flank for single-exon clusters of a long cDNA.
    let (q_slice_start, q_slice_end) = if qlen <= 320 || (cand.q_max - cand.q_min) as usize * 2 >= qlen
    {
        (0usize, qlen)
    } else {
        let flank = 48usize;
        (
            (cand.q_min as usize).saturating_sub(flank),
            (cand.q_max as usize + flank).min(qlen),
        )
    };
    let q_slice = &oriented_q[q_slice_start..q_slice_end];
    if q_slice.is_empty() {
        return None;
    }

    let mid_diag = (cand.diag_min + cand.diag_max) / 2;
    let est_ref_start = (mid_diag + q_slice_start as i64).max(1) as u64;
    let est_ref_end = (mid_diag + q_slice_end as i64 - 1).max(1) as u64;

    // Fast path: ungapped exact / pure-substitution check along the exact seed diagonal!
    if cand.diag_min == cand.diag_max && est_ref_start >= 1 && est_ref_end <= chrom_len {
        if let Ok(ref_exact) = genome.fetch_sequence(chrom, est_ref_start, est_ref_end) {
            if ref_exact.len() == q_slice.len() {
                if let Some(ungapped) =
                    try_ungapped_block(est_ref_start, q_slice_start, q_slice, &ref_exact)
                {
                    return Some(ungapped);
                }
            }
        }
    }

    // Banded Gotoh affine-gap Smith-Waterman alignment
    let band = ((cand.diag_max - cand.diag_min).unsigned_abs() as usize + 16)
        .max(q_slice.len() / 8)
        .clamp(16, 64);
    let pad = (band + 16) as u64;
    let fetch_start = est_ref_start.saturating_sub(pad).max(1);
    let fetch_end = est_ref_end.saturating_add(pad).min(chrom_len);
    if fetch_end < fetch_start {
        return None;
    }
    let ref_slice = genome.fetch_sequence(chrom, fetch_start, fetch_end).ok()?;
    if ref_slice.is_empty() {
        return None;
    }

    banded_sw_gotoh(
        fetch_start,
        &ref_slice,
        q_slice_start,
        q_slice,
        mid_diag,
        band,
    )
}

/// Fast O(L) ungapped local alignment (Kadane's max-subarray) along a single diagonal.
/// Used when the alignment is clean/ungapped (>= 90% identity across the slice with full end-to-end match),
/// falling back to banded DP whenever indels or terminal drops might exist.
fn try_ungapped_block(
    ref_start: u64,
    q_offset: usize,
    q_slice: &[u8],
    ref_slice: &[u8],
) -> Option<RefinedBlock> {
    let mut matches = 0usize;
    let mut mismatches = 0usize;
    let mut mm_pos = Vec::new();
    for i in 0..q_slice.len() {
        let qb = q_slice[i];
        let rb = ref_slice[i];
        if qb == rb && qb != b'N' {
            matches += 1;
        } else {
            mismatches += 1;
            mm_pos.push(BlatMismatch {
                ref_pos: ref_start + i as u64,
                query_base: qb,
                ref_base: rb,
            });
        }
    }
    let len = q_slice.len();
    // Accept fast path when exact match or very clean ungapped alignment with matching ends
    let ends_match = q_slice[0] == ref_slice[0] && q_slice[len - 1] == ref_slice[len - 1];
    if mismatches == 0 || (ends_match && matches * 100 >= len * 92) {
        let score = (matches as i32) * 2 - (mismatches as i32) * 3;
        if score <= 0 {
            return None;
        }
        return Some(RefinedBlock {
            ref_start,
            ref_end: ref_start + len as u64 - 1,
            q_start0: q_offset,
            q_end0_excl: q_offset + len,
            score,
            matches,
            mismatches,
            insertions: 0,
            deletions: 0,
            gap_opens: 0,
            cigar: vec![CigarOp::Match(len as u32)],
            mismatch_positions: mm_pos,
        });
    }
    None
}

/// Banded Gotoh affine-gap Smith-Waterman local aligner.
///
/// Band centered on `center_diag = (fetch_start + j) - (q_offset + i)`:
/// for row `i` (`1..=m`), column `j` spans `[center_j - band ..= center_j + band]`.
fn banded_sw_gotoh(
    fetch_start: u64,
    ref_slice: &[u8],
    q_offset: usize,
    q_slice: &[u8],
    center_diag: i64,
    band: usize,
) -> Option<RefinedBlock> {
    const MATCH_SCORE: i32 = 2;
    const MISMATCH_PEN: i32 = -3;
    const GAP_OPEN: i32 = 5;
    const GAP_EXT: i32 = 1;
    const NEG_INF: i32 = -1_000_000;

    let m = q_slice.len();
    let n = ref_slice.len();
    let w = 2 * band + 1;
    let rows = m + 1;

    // Band center in 1-based column j for row i (1-based):
    // ref_pos = fetch_start + (j - 1), q_pos = q_offset + (i - 1)
    // ref_pos - q_pos == center_diag => j = center_diag + q_offset + i - fetch_start
    let base_shift = center_diag + q_offset as i64 - fetch_start as i64;
    let col_min = |i: usize| -> i64 { base_shift + i as i64 - band as i64 };

    // Traceback flags per cell (packed u8):
    // bits 0..2: H source (0=stop, 1=diag, 2=up/ins, 3=left/del)
    // bit 2: E (ins/up) came from E (1) vs H (0)
    // bit 3: F (del/left) came from F (1) vs H (0)
    let mut tb = vec![0u8; rows * w];
    let mut h_prev = vec![0i32; w];
    let mut e_prev = vec![NEG_INF; w];
    let mut h_cur = vec![0i32; w];
    let mut e_cur = vec![NEG_INF; w];

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=m {
        h_cur.fill(0);
        e_cur.fill(NEG_INF);
        let cmin = col_min(i);
        let prev_cmin = col_min(i - 1);
        let qb = q_slice[i - 1];

        let mut f_val = NEG_INF;
        for b_idx in 0..w {
            let j_signed = cmin + b_idx as i64;
            if j_signed < 1 || j_signed > n as i64 {
                f_val = NEG_INF;
                continue;
            }
            let j = j_signed as usize;
            let rb = ref_slice[j - 1];
            let sub = if qb == rb && qb != b'N' {
                MATCH_SCORE
            } else {
                MISMATCH_PEN
            };

            // Diagonal predecessor: (i-1, j-1)
            let diag_off = (j_signed - 1) - prev_cmin;
            let h_diag = if diag_off >= 0 && (diag_off as usize) < w {
                h_prev[diag_off as usize] + sub
            } else {
                sub
            };

            // Up predecessor (insertion in query: consumes query base i, keeps ref j): (i-1, j)
            let up_off = j_signed - prev_cmin;
            let (e_now, e_from_e) = if up_off >= 0 && (up_off as usize) < w {
                let open = h_prev[up_off as usize] - GAP_OPEN - GAP_EXT;
                let ext = e_prev[up_off as usize] - GAP_EXT;
                if ext >= open {
                    (ext, true)
                } else {
                    (open, false)
                }
            } else {
                (NEG_INF, false)
            };
            e_cur[b_idx] = e_now;

            // Left predecessor (deletion from ref: consumes ref base j, keeps query i): (i, j-1)
            let (f_now, f_from_f) = if b_idx > 0 {
                let open = h_cur[b_idx - 1] - GAP_OPEN - GAP_EXT;
                let ext = f_val - GAP_EXT;
                if ext >= open {
                    (ext, true)
                } else {
                    (open, false)
                }
            } else {
                (NEG_INF, false)
            };
            f_val = f_now;

            let mut h_val = 0i32;
            let mut h_src = 0u8;
            if h_diag > h_val {
                h_val = h_diag;
                h_src = 1;
            }
            if e_now > h_val {
                h_val = e_now;
                h_src = 2;
            }
            if f_now > h_val {
                h_val = f_now;
                h_src = 3;
            }
            h_cur[b_idx] = h_val;

            let mut flag = h_src;
            if e_from_e {
                flag |= 1 << 2;
            }
            if f_from_f {
                flag |= 1 << 3;
            }
            tb[i * w + b_idx] = flag;

            if h_val > best_score {
                best_score = h_val;
                best_i = i;
                best_j = j;
            }
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
        std::mem::swap(&mut e_prev, &mut e_cur);
    }

    if best_score <= 0 || best_i == 0 || best_j == 0 {
        return None;
    }

    // Traceback from (best_i, best_j)
    let mut i = best_i;
    let mut j = best_j;
    let mut state = 0u8; // 0 = H, 1 = E (Ins), 2 = F (Del)
    let mut raw_ops: Vec<u8> = Vec::with_capacity(best_i + 16); // b'M', b'I', b'D'
    let mut matches = 0usize;
    let mut mismatches = 0usize;
    let mut insertions = 0usize;
    let mut deletions = 0usize;
    let mut gap_opens = 0usize;
    let mut mm_positions: Vec<BlatMismatch> = Vec::new();

    while i > 0 && j > 0 {
        let cmin = col_min(i);
        let off = j as i64 - cmin;
        if off < 0 || (off as usize) >= w {
            break;
        }
        let flag = tb[i * w + off as usize];
        match state {
            0 => {
                let src = flag & 0b11;
                match src {
                    0 => break,
                    1 => {
                        let qb = q_slice[i - 1];
                        let rb = ref_slice[j - 1];
                        if qb == rb && qb != b'N' {
                            matches += 1;
                        } else {
                            mismatches += 1;
                            mm_positions.push(BlatMismatch {
                                ref_pos: fetch_start + (j - 1) as u64,
                                query_base: qb,
                                ref_base: rb,
                            });
                        }
                        raw_ops.push(b'M');
                        i -= 1;
                        j -= 1;
                    }
                    2 => {
                        gap_opens += 1;
                        state = 1;
                    }
                    3 => {
                        gap_opens += 1;
                        state = 2;
                    }
                    _ => break,
                }
            }
            1 => {
                // E state: insertion in query
                raw_ops.push(b'I');
                insertions += 1;
                let stay_e = (flag & (1 << 2)) != 0;
                i -= 1;
                if !stay_e {
                    state = 0;
                }
            }
            2 => {
                // F state: deletion in query / from reference
                raw_ops.push(b'D');
                deletions += 1;
                let stay_f = (flag & (1 << 3)) != 0;
                j -= 1;
                if !stay_f {
                    state = 0;
                }
            }
            _ => break,
        }
    }

    if raw_ops.is_empty() || matches == 0 {
        return None;
    }

    raw_ops.reverse();
    mm_positions.reverse();

    // Compress raw ops to CIGAR
    let cigar = compress_ops(&raw_ops);
    let q_start_rel = i;
    let r_start_rel = j;

    Some(RefinedBlock {
        ref_start: fetch_start + r_start_rel as u64,
        ref_end: fetch_start + (best_j - 1) as u64,
        q_start0: q_offset + q_start_rel,
        q_end0_excl: q_offset + best_i,
        score: best_score,
        matches,
        mismatches,
        insertions,
        deletions,
        gap_opens,
        cigar,
        mismatch_positions: mm_positions,
    })
}

fn compress_ops(raw_ops: &[u8]) -> Vec<CigarOp> {
    let mut cigar = Vec::new();
    let mut cur = 0u8;
    let mut run = 0u32;
    let flush = |cigar: &mut Vec<CigarOp>, op: u8, n: u32| {
        if n == 0 {
            return;
        }
        let cop = match op {
            b'M' => CigarOp::Match(n),
            b'I' => CigarOp::Ins(n),
            b'D' => CigarOp::Del(n),
            _ => return,
        };
        cigar.push(cop);
    };
    for &op in raw_ops {
        if op == cur {
            run += 1;
        } else {
            flush(&mut cigar, cur, run);
            cur = op;
            run = 1;
        }
    }
    flush(&mut cigar, cur, run);
    cigar
}

/// Deduplicate single-block alignments, perform BLAT-style multi-exon spliced chaining when
/// `opts.max_intron > 0`, filter by identity & query coverage, and return `BlatHit`s.
fn assemble_and_filter_hits(
    genome: &ReferenceGenome,
    chrom: &str,
    is_minus: bool,
    mut blocks: Vec<RefinedBlock>,
    qidx: &QuerySeedIndex,
    opts: &BlatOptions,
) -> Vec<BlatHit> {
    // 1. Deduplicate near-identical overlapping refined blocks on the same strand
    blocks.sort_by(|a, b| b.score.cmp(&a.score).then_with(|| a.ref_start.cmp(&b.ref_start)));
    let mut unique_blocks: Vec<RefinedBlock> = Vec::new();
    for blk in blocks {
        let dup = unique_blocks.iter().any(|u| {
            let ov_start = u.ref_start.max(blk.ref_start);
            let ov_end = u.ref_end.min(blk.ref_end);
            if ov_end < ov_start {
                return false;
            }
            let ov = ov_end - ov_start + 1;
            let min_span = (u.ref_end - u.ref_start + 1).min(blk.ref_end - blk.ref_start + 1);
            ov * 10 >= min_span * 6
        });
        if !dup {
            unique_blocks.push(blk);
        }
    }

    let mut hits: Vec<BlatHit> = Vec::new();

    // 2. BLAT-style spliced multi-block chaining
    let mut used_in_chain = vec![false; unique_blocks.len()];
    if opts.max_intron > 0 && unique_blocks.len() >= 2 {
        unique_blocks.sort_by_key(|b| (b.ref_start, b.q_start0));
        let n = unique_blocks.len();
        let mut dp_score = vec![0i32; n];
        let mut dp_prev: Vec<Option<usize>> = vec![None; n];

        for i in 0..n {
            dp_score[i] = unique_blocks[i].score;
        }

        for j in 1..n {
            let bj = &unique_blocks[j];
            for i in (0..j).rev() {
                let bi = &unique_blocks[i];
                if bj.ref_start <= bi.ref_end {
                    continue;
                }
                let intron_len = bj.ref_start - bi.ref_end - 1;
                if intron_len > opts.max_intron {
                    // Since sorted by ref_start, earlier blocks could have even larger gap,
                    // though they could be longer; safe break if ref_start distance > max_intron + 50_000
                    if bj.ref_start.saturating_sub(bi.ref_start) > opts.max_intron + 50_000 {
                        break;
                    }
                    continue;
                }
                if intron_len < 15 {
                    continue;
                }
                // Check query collinearity (allow small splice-site microhomology <= 16 bp or small unaligned gap <= 32 bp)
                if bj.q_end0_excl <= bi.q_end0_excl || bj.q_start0 <= bi.q_start0 {
                    continue;
                }
                let q_overlap = bi.q_end0_excl.saturating_sub(bj.q_start0);
                let q_gap = bj.q_start0.saturating_sub(bi.q_end0_excl);
                if q_overlap > 16 || q_gap > 32 {
                    continue;
                }
                let intron_pen = 4 + (intron_len.ilog2() as i32);
                let overlap_pen = (q_overlap as i32) * 2;
                let gap_pen = (q_gap as i32) * 3;
                let cand_score = dp_score[i] + bj.score - intron_pen - overlap_pen - gap_pen;
                if cand_score > dp_score[j] {
                    dp_score[j] = cand_score;
                    dp_prev[j] = Some(i);
                }
            }
        }

        // Extract top non-overlapping multi-block chains
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| dp_score[b].cmp(&dp_score[a]));
        for end_idx in order {
            if used_in_chain[end_idx] || dp_prev[end_idx].is_none() {
                continue;
            }
            let mut chain_indices = Vec::new();
            let mut cur = Some(end_idx);
            let mut conflict = false;
            while let Some(idx) = cur {
                if used_in_chain[idx] {
                    conflict = true;
                    break;
                }
                chain_indices.push(idx);
                cur = dp_prev[idx];
            }
            if conflict || chain_indices.len() < 2 {
                continue;
            }
            chain_indices.reverse();
            if let Some(hit) = build_spliced_hit(
                genome,
                chrom,
                is_minus,
                &chain_indices
                    .iter()
                    .map(|&i| &unique_blocks[i])
                    .collect::<Vec<_>>(),
                qidx,
                opts,
            ) {
                for &idx in &chain_indices {
                    used_in_chain[idx] = true;
                }
                hits.push(hit);
            }
        }
    }

    // 3. Emit standalone single-block hits (not already consumed by a better chain)
    for (idx, blk) in unique_blocks.iter().enumerate() {
        if used_in_chain[idx] {
            continue;
        }
        if let Some(hit) = block_to_hit(chrom, is_minus, blk, qidx, opts) {
            hits.push(hit);
        }
    }

    // 4. Deduplicate overlapping final hits on the same strand
    hits.sort_by(|a, b| b.score.cmp(&a.score).then_with(|| a.start.cmp(&b.start)));
    let mut deduped: Vec<BlatHit> = Vec::with_capacity(hits.len());
    for h in hits {
        let overlaps = deduped.iter().any(|existing| {
            let s = existing.start.max(h.start);
            let e = existing.end.min(h.end);
            if e < s {
                return false;
            }
            let ov = e - s + 1;
            let min_len = existing.genomic_span().min(h.genomic_span());
            ov * 10 >= min_len * 6
        });
        if !overlaps {
            deduped.push(h);
        }
    }
    deduped
}

fn block_to_hit(
    chrom: &str,
    is_minus: bool,
    blk: &RefinedBlock,
    qidx: &QuerySeedIndex,
    opts: &BlatOptions,
) -> Option<BlatHit> {
    let qlen = qidx.query_len();
    let aligned_q = blk.q_end0_excl.saturating_sub(blk.q_start0);
    let denom = blk.matches + blk.mismatches + blk.insertions + blk.deletions;
    if denom == 0 || aligned_q == 0 {
        return None;
    }
    let identity_pct = (blk.matches as f32 / denom as f32) * 100.0;
    let query_cov_pct = (aligned_q as f32 / qlen as f32) * 100.0;
    if identity_pct + 1e-4 < opts.min_identity_pct || query_cov_pct + 1e-4 < opts.min_query_cov_pct
    {
        return None;
    }

    let (q_start, q_end) = oriented_to_original_q(blk.q_start0, blk.q_end0_excl, qlen, is_minus);
    let blat_score = blk.matches as i32 - blk.mismatches as i32 - blk.gap_opens as i32;

    Some(BlatHit {
        id: 0,
        query_index: qidx.query_index,
        query_name: qidx.query_name.clone(),
        query_len: qlen,
        chrom: chrom.to_string(),
        start: blk.ref_start,
        end: blk.ref_end,
        strand: if is_minus { Strand::Minus } else { Strand::Plus },
        q_start,
        q_end,
        q_oriented_start0: blk.q_start0,
        score: blat_score,
        matches: blk.matches,
        mismatches: blk.mismatches,
        insertions: blk.insertions,
        deletions: blk.deletions,
        gap_opens: blk.gap_opens,
        identity_pct,
        query_cov_pct,
        cigar: blk.cigar.clone(),
        blocks: vec![BlatBlock {
            ref_start: blk.ref_start,
            ref_end: blk.ref_end,
            q_oriented_start: blk.q_start0 + 1,
            q_oriented_end: blk.q_end0_excl,
        }],
        mismatch_positions: blk.mismatch_positions.clone(),
    })
}

fn build_spliced_hit(
    genome: &ReferenceGenome,
    chrom: &str,
    is_minus: bool,
    chain: &[&RefinedBlock],
    qidx: &QuerySeedIndex,
    opts: &BlatOptions,
) -> Option<BlatHit> {
    if chain.len() < 2 {
        return None;
    }
    let qlen = qidx.query_len();
    let mut combined_cigar: Vec<CigarOp> = Vec::new();
    let mut blat_blocks: Vec<BlatBlock> = Vec::with_capacity(chain.len());
    let mut total_matches = 0usize;
    let mut total_mismatches = 0usize;
    let mut total_ins = 0usize;
    let mut total_del = 0usize;
    let mut total_gap_opens = 0usize;
    let mut all_mm: Vec<BlatMismatch> = Vec::new();

    let oriented_q = if is_minus {
        &qidx.query_minus
    } else {
        &qidx.query_plus
    };

    // Copy mutable per-block boundaries so splice microhomology / SW overhangs are split at
    // the highest-scoring (and canonical GT..AG / CT..AC) splice boundary.
    let mut trimmed_blocks: Vec<(u64, u64, usize, usize, Vec<CigarOp>)> = chain
        .iter()
        .map(|b| (b.ref_start, b.ref_end, b.q_start0, b.q_end0_excl, b.cigar.clone()))
        .collect();

    for i in 0..trimmed_blocks.len() - 1 {
        let ov = trimmed_blocks[i].3.saturating_sub(trimmed_blocks[i + 1].2);
        if ov > 0 {
            let (ls, le, lqs, _lqe, ref lcigar) = trimmed_blocks[i];
            let (rs, re, rqs, _rqe, ref rcigar) = trimmed_blocks[i + 1];
            let l_rseq = genome.fetch_sequence(chrom, ls, le).unwrap_or_default();
            let r_rseq = genome.fetch_sequence(chrom, rs, re).unwrap_or_default();

            // Precompute per-query-base alignment score for the overlapping tail of left block
            // and overlapping head of right block so we pick the mathematically optimal splice cut!
            let l_scores = cigar_query_step_scores(lcigar, &l_rseq, &oriented_q[lqs..]);
            let r_scores = cigar_query_step_scores(rcigar, &r_rseq, &oriented_q[rqs..]);

            let mut best_tl = ov;
            let mut best_tr = 0usize;
            let mut best_val = i32::MIN;

            for cut in 0..=ov {
                let tl = ov - cut; // query bases trimmed from left block tail
                let tr = cut;      // query bases trimmed from right block head
                // Score of kept bases in the overlap window:
                // left keeps `cut` bases at the start of its last `ov` bases;
                // right keeps `ov - cut` bases at the end of its first `ov` bases.
                let l_ov_start = l_scores.len().saturating_sub(ov);
                let l_kept: i32 = l_scores[l_ov_start..(l_ov_start + cut).min(l_scores.len())]
                    .iter()
                    .sum();
                let r_ov_end = ov.min(r_scores.len());
                let r_kept: i32 = r_scores[tr.min(r_ov_end)..r_ov_end].iter().sum();

                let l_ref_rem = cigar_ref_removed_right(lcigar, tl);
                let r_ref_rem = cigar_ref_removed_left(rcigar, tr);
                let new_le = le.saturating_sub(l_ref_rem);
                let new_rs = rs.saturating_add(r_ref_rem);
                let mut splice_bonus = 0i32;
                if new_rs > new_le + 4 {
                    if let (Ok(d), Ok(a)) = (
                        genome.fetch_sequence(chrom, new_le + 1, new_le + 2),
                        genome.fetch_sequence(chrom, new_rs.saturating_sub(2), new_rs.saturating_sub(1)),
                    ) {
                        if (d.as_slice() == b"GT" && a.as_slice() == b"AG")
                            || (d.as_slice() == b"CT" && a.as_slice() == b"AC")
                        {
                            splice_bonus = 6;
                        }
                    }
                }
                let val = l_kept + r_kept + splice_bonus;
                if val > best_val {
                    best_val = val;
                    best_tl = tl;
                    best_tr = tr;
                }
            }

            if best_tl > 0 {
                let ref_rem = trim_cigar_right(&mut trimmed_blocks[i].4, best_tl);
                trimmed_blocks[i].1 = trimmed_blocks[i].1.saturating_sub(ref_rem);
                trimmed_blocks[i].3 = trimmed_blocks[i].3.saturating_sub(best_tl);
            }
            if best_tr > 0 {
                let ref_rem = trim_cigar_left(&mut trimmed_blocks[i + 1].4, best_tr);
                trimmed_blocks[i + 1].0 = trimmed_blocks[i + 1].0.saturating_add(ref_rem);
                trimmed_blocks[i + 1].2 += best_tr;
            }
        }
    }

    for (idx, (rs, re, qs, qe, cigar)) in trimmed_blocks.iter().enumerate() {
        if *re < *rs || *qe <= *qs || cigar.is_empty() {
            return None;
        }
        if idx > 0 {
            let prev_re = trimmed_blocks[idx - 1].1;
            let prev_qe = trimmed_blocks[idx - 1].3;
            let intron = rs.saturating_sub(prev_re + 1);
            if intron == 0 {
                return None;
            }
            let q_gap = qs.saturating_sub(prev_qe);
            if q_gap > 0 {
                combined_cigar.push(CigarOp::Ins(q_gap as u32));
                total_ins += q_gap;
                total_gap_opens += 1;
            }
            combined_cigar.push(CigarOp::Skip(intron as u32));
        }
        combined_cigar.extend_from_slice(cigar);
        blat_blocks.push(BlatBlock {
            ref_start: *rs,
            ref_end: *re,
            q_oriented_start: *qs + 1,
            q_oriented_end: *qe,
        });

        // Re-tally exact match/mismatch stats for the (possibly trimmed) block
        if let Ok(rseq) = genome.fetch_sequence(chrom, *rs, *re) {
            let mut rp = 0usize;
            let mut qp = *qs;
            for &op in cigar {
                match op {
                    CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) => {
                        for _ in 0..n {
                            let qb = oriented_q.get(qp).copied().unwrap_or(b'N');
                            let rb = rseq.get(rp).copied().unwrap_or(b'N');
                            if qb == rb && qb != b'N' {
                                total_matches += 1;
                            } else {
                                total_mismatches += 1;
                                all_mm.push(BlatMismatch {
                                    ref_pos: *rs + rp as u64,
                                    query_base: qb,
                                    ref_base: rb,
                                });
                            }
                            rp += 1;
                            qp += 1;
                        }
                    }
                    CigarOp::Ins(n) => {
                        total_ins += n as usize;
                        total_gap_opens += 1;
                        qp += n as usize;
                    }
                    CigarOp::Del(n) => {
                        total_del += n as usize;
                        total_gap_opens += 1;
                        rp += n as usize;
                    }
                    _ => {}
                }
            }
        }
    }

    let first = trimmed_blocks.first()?;
    let last = trimmed_blocks.last()?;
    let aligned_q = last.3.saturating_sub(first.2);
    let denom = total_matches + total_mismatches + total_ins + total_del;
    if denom == 0 || aligned_q == 0 {
        return None;
    }
    let identity_pct = (total_matches as f32 / denom as f32) * 100.0;
    let query_cov_pct = (aligned_q as f32 / qlen as f32) * 100.0;
    if identity_pct + 1e-4 < opts.min_identity_pct || query_cov_pct + 1e-4 < opts.min_query_cov_pct
    {
        return None;
    }

    let (q_start, q_end) = oriented_to_original_q(first.2, last.3, qlen, is_minus);
    let intron_count = blat_blocks.len().saturating_sub(1) as i32;
    let blat_score =
        total_matches as i32 - total_mismatches as i32 - total_gap_opens as i32 - intron_count;

    Some(BlatHit {
        id: 0,
        query_index: qidx.query_index,
        query_name: qidx.query_name.clone(),
        query_len: qlen,
        chrom: chrom.to_string(),
        start: first.0,
        end: last.1,
        strand: if is_minus { Strand::Minus } else { Strand::Plus },
        q_start,
        q_end,
        q_oriented_start0: first.2,
        score: blat_score,
        matches: total_matches,
        mismatches: total_mismatches,
        insertions: total_ins,
        deletions: total_del,
        gap_opens: total_gap_opens,
        identity_pct,
        query_cov_pct,
        cigar: combined_cigar,
        blocks: blat_blocks,
        mismatch_positions: all_mm,
    })
}

/// Per-query-base alignment score contribution for a CIGAR block (used for optimal splice-boundary placement).
fn cigar_query_step_scores(cigar: &[CigarOp], rseq: &[u8], qseq: &[u8]) -> Vec<i32> {
    let mut scores = Vec::new();
    let mut rp = 0usize;
    let mut qp = 0usize;
    let mut pending_del_pen = 0i32;
    for &op in cigar {
        match op {
            CigarOp::Match(n) | CigarOp::Eq(n) | CigarOp::Diff(n) => {
                for _ in 0..n {
                    let qb = qseq.get(qp).copied().unwrap_or(b'N');
                    let rb = rseq.get(rp).copied().unwrap_or(b'N');
                    let s = if qb == rb && qb != b'N' { 2 } else { -3 };
                    scores.push(s + pending_del_pen);
                    pending_del_pen = 0;
                    rp += 1;
                    qp += 1;
                }
            }
            CigarOp::Ins(n) => {
                for idx in 0..n {
                    let pen = if idx == 0 { -6 } else { -1 };
                    scores.push(pen + pending_del_pen);
                    pending_del_pen = 0;
                    qp += 1;
                }
            }
            CigarOp::Del(n) => {
                pending_del_pen += -5 - (n as i32);
                rp += n as usize;
            }
            _ => {}
        }
    }
    scores
}

fn cigar_ref_removed_right(cigar: &[CigarOp], n: usize) -> u64 {
    let mut copy = cigar.to_vec();
    trim_cigar_right(&mut copy, n)
}

fn cigar_ref_removed_left(cigar: &[CigarOp], n: usize) -> u64 {
    let mut copy = cigar.to_vec();
    trim_cigar_left(&mut copy, n)
}

/// Trim `n` query-consuming bases from the right end of `cigar`, returning how many
/// reference bases were removed (including any trailing deletions exposed by the trim).
fn trim_cigar_right(cigar: &mut Vec<CigarOp>, mut n: usize) -> u64 {
    let mut ref_removed = 0u64;
    while n > 0 {
        let Some(last) = cigar.last_mut() else {
            break;
        };
        match last {
            CigarOp::Match(len) | CigarOp::Eq(len) | CigarOp::Diff(len) => {
                let take = (*len as usize).min(n);
                *len -= take as u32;
                n -= take;
                ref_removed += take as u64;
                if *len == 0 {
                    cigar.pop();
                }
            }
            CigarOp::Ins(len) => {
                let take = (*len as usize).min(n);
                *len -= take as u32;
                n -= take;
                if *len == 0 {
                    cigar.pop();
                }
            }
            CigarOp::Del(len) | CigarOp::Skip(len) => {
                ref_removed += *len as u64;
                cigar.pop();
            }
            _ => {
                cigar.pop();
            }
        }
    }
    while let Some(CigarOp::Del(len) | CigarOp::Skip(len)) = cigar.last().copied() {
        ref_removed += len as u64;
        cigar.pop();
    }
    ref_removed
}

/// Trim `n` query-consuming bases from the left end of `cigar`, returning how many
/// reference bases were removed (including any leading deletions exposed by the trim).
fn trim_cigar_left(cigar: &mut Vec<CigarOp>, mut n: usize) -> u64 {
    let mut ref_removed = 0u64;
    while n > 0 && !cigar.is_empty() {
        match &mut cigar[0] {
            CigarOp::Match(len) | CigarOp::Eq(len) | CigarOp::Diff(len) => {
                let take = (*len as usize).min(n);
                *len -= take as u32;
                n -= take;
                ref_removed += take as u64;
                if *len == 0 {
                    cigar.remove(0);
                }
            }
            CigarOp::Ins(len) => {
                let take = (*len as usize).min(n);
                *len -= take as u32;
                n -= take;
                if *len == 0 {
                    cigar.remove(0);
                }
            }
            CigarOp::Del(len) | CigarOp::Skip(len) => {
                ref_removed += *len as u64;
                cigar.remove(0);
            }
            _ => {
                cigar.remove(0);
            }
        }
    }
    while let Some(CigarOp::Del(len) | CigarOp::Skip(len)) = cigar.first().copied() {
        ref_removed += len as u64;
        cigar.remove(0);
    }
    ref_removed
}

fn oriented_to_original_q(
    q_start0: usize,
    q_end0_excl: usize,
    qlen: usize,
    is_minus: bool,
) -> (usize, usize) {
    if is_minus {
        let s = qlen.saturating_sub(q_end0_excl) + 1;
        let e = qlen.saturating_sub(q_start0);
        (s.min(e), s.max(e))
    } else {
        (q_start0 + 1, q_end0_excl)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_and_revcomp_multi_loci_detection() {
        let mut seq1 = vec![b'A'; 5000];
        // Build deterministic pseudorandom background
        let bases = [b'A', b'C', b'G', b'T'];
        let mut x = 123456789u64;
        for b in &mut seq1 {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
            *b = bases[((x >> 32) % 4) as usize];
        }
        let target = b"ACGTACGTGCATGCTAGCTAGGCTATCGATCGTAGCTAGCTAGC"; // 44 bp
        let target_rc = reverse_complement(target);
        // Plant exact + hit at 501, 1-mismatch + hit at 2001, and exact - hit at 3801
        seq1[500..500 + target.len()].copy_from_slice(target);
        let mut mutated = target.to_vec();
        mutated[20] = if mutated[20] == b'A' { b'G' } else { b'A' };
        seq1[2000..2000 + mutated.len()].copy_from_slice(&mutated);
        seq1[3800..3800 + target_rc.len()].copy_from_slice(&target_rc);

        let genome = ReferenceGenome::from_in_memory("test", vec![("chr1".into(), seq1)]);
        let opts = BlatOptions {
            min_identity_pct: 85.0,
            min_query_cov_pct: 80.0,
            ..Default::default()
        };
        let res = run_blat_search(
            &genome,
            std::str::from_utf8(target).unwrap(),
            &opts,
            &GenomicLocus::new("chr1", 1, 1000),
        )
        .unwrap();

        assert_eq!(res.hits.len(), 3, "expected 3 hits, got {:?}", res.hits);
        // Top two should be exact (100% identity), one + at 501 and one - at 3801
        assert!(res.hits[0].is_exact());
        assert!(res.hits[1].is_exact());
        assert!(res.hits.iter().any(|h| h.start == 501 && h.strand == Strand::Plus));
        assert!(res.hits.iter().any(|h| h.start == 3801 && h.strand == Strand::Minus));
        let mut_hit = res.hits.iter().find(|h| h.start == 2001).unwrap();
        assert_eq!(mut_hit.mismatches, 1);
        assert_eq!(mut_hit.mismatch_positions.len(), 1);
    }

    #[test]
    fn indel_and_spliced_cdna_blat_alignment() {
        let bases = [b'A', b'C', b'G', b'T'];
        let make_random = |seed: u64, len: usize| -> Vec<u8> {
            let mut x = seed;
            (0..len)
                .map(|_| {
                    x = x
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    bases[((x >> 33) % 4) as usize]
                })
                .collect()
        };
        let mut chr17 = make_random(0x1111_2222, 12_000);
        // Plant canonical GT..AG splice sites around exon 1 [2850..=3200] & exon 2 [4200..=4550]
        chr17[3200..3202].copy_from_slice(b"GT");
        chr17[4197..4199].copy_from_slice(b"AG");
        let chr7 = make_random(0x3333_4444, 8_000);
        let chr1 = make_random(0x5555_6666, 6_000);
        let genome = ReferenceGenome::from_in_memory(
            "synthetic",
            vec![
                ("chr17".into(), chr17),
                ("chr7".into(), chr7),
                ("chr1".into(), chr1),
            ],
        );

        // Stitch 2 exons from chr17: [2850..=3200] and [4200..=4550] (intron = 999 bp)
        let ex1 = genome.fetch_sequence("chr17", 2850, 3200).unwrap();
        let ex2 = genome.fetch_sequence("chr17", 4200, 4550).unwrap();
        let mut cdna = Vec::new();
        cdna.extend_from_slice(&ex1);
        cdna.extend_from_slice(&ex2);
        // Introduce a 2bp deletion inside exon 1 and a substitution inside exon 2
        cdna.remove(120);
        cdna.remove(120);
        let pos2 = ex1.len() - 2 + 80;
        cdna[pos2] = if cdna[pos2] == b'A' { b'T' } else { b'A' };

        let opts = BlatOptions::default();
        let res = run_blat_search(
            &genome,
            &format!(">TP53_cDNA\n{}", String::from_utf8_lossy(&cdna)),
            &opts,
            &GenomicLocus::new("chr17", 1, 10_000),
        )
        .unwrap();

        assert!(!res.hits.is_empty());
        let top = &res.hits[0];
        assert_eq!(top.chrom, "chr17", "all hits: {:#?}", res.hits);
        assert_eq!(top.blocks.len(), 2, "expected 2 spliced exon blocks: {:?}", top.blocks);
        assert_eq!(top.start, 2850);
        assert_eq!(top.end, 4550);
        assert!(top.query_cov_pct > 99.0);
        assert!(top.identity_pct > 98.0);
        assert!(
            top.cigar.iter().any(|op| matches!(op, CigarOp::Skip(999))),
            "unexpected cigar: {:?}, blocks: {:?}",
            top.cigar,
            top.blocks
        );

        let pw = build_pairwise_alignment(&genome, top, &res.queries[0].seq, 60).unwrap();
        assert!(pw.rows.iter().any(|r| r.is_intron_break == Some(999)));
    }
}
